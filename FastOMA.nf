// Import nf-schema functions
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'

// With Nextflow 26, values given on the command line reach the pipeline as strings (`--report false`
// is the string "false", which is truthy; `--memory_multiplier 2` is "2"), even after
// validateParameters(). Boolean and numeric params are therefore read with
// `.toString().toBoolean()` and `.toString() as BigDecimal` wherever they are used, also in the
// config files.


//Set dynamic defaults for input/output paths before validation
params.input           = params.input ?: "${projectDir}/testdata/in_folder"
params.proteome_folder = params.proteome_folder ?: "${params.input}/proteome"
params.hogmap_in       = params.hogmap_in ?: "${params.input}/hogmap_in"
params.splice_folder   = params.splice_folder ?: "${params.input}/splice"
params.species_tree    = params.species_tree ?: "${params.input}/species_tree.nwk"

// Utility process to fetch remote datasets
process fetchRemoteData {
    // Cache in a dedicated cache directory
    storeDir "${params.test_data_cache ?: "${launchDir}/.test-datasets"}"
    tag "fetch data from ${url}"

    input:
    val url

    output:
    path "${dataset_name}", emit: testDataDir

    script:
    dataset_name=url.toString().tokenize('/').last().replaceAll(/\.(tar\.gz|tgz)(\?.*)?$/, '')
    """
    python3 - <<'EOF'
import os
import requests
import tarfile

url = "${url}"
outfile = "dataset.tar.gz"
outdir = "${dataset_name}"

os.makedirs(outdir, exist_ok=True)

# Download dataset
print("Downloading dataset from:", url)
with requests.get(url, stream=True) as r:
    r.raise_for_status()
    with open(outfile, "wb") as f:
        for chunk in r.iter_content(chunk_size=8192):
            f.write(chunk)

# Extract tar.gz
print("Extracting dataset to:", outdir)
with tarfile.open(outfile, "r:gz") as tar:
    tar.extractall(outdir)

print("Download and extraction completed.")
EOF
    """
}


// Utility Process to extract a local archive file as input data
process extractLocalArchive {
    storeDir "${params.test_data_cache ?: "${launchDir}/.test-datasets"}"
    tag "extract ${archive.name}"

    input:
    path archive

    output:
    path "${archive.baseName}", emit: extractedDir

    script:
    """
    echo "Extracting local archive: ${archive}"
    
    mkdir -p ${archive.baseName}
    
    if [[ "${archive}" == *.zip ]]; then
        unzip -q ${archive} -d ${archive.baseName}
    else
        tar -xzf ${archive} -C ${archive.baseName}
    fi
    
    echo "Extraction completed."
    ls -la ${archive.baseName}/
    """
}


process check_input{
  label "process_single"
  publishDir params.output_folder, mode: 'copy'

  input:
    path proteome_folder
    path hogmap_folder
    path species_tree
    path omamerdb
    path splice_folder
  output:
    path "species_tree_checked.nwk"
    val "check_completed"
  script:
    """
    fastoma-check-input --proteomes ${proteome_folder} \
                        --species-tree ${species_tree} \
                        --out-tree species_tree_checked.nwk \
                        --splice ${splice_folder} \
                        --hogmap ${hogmap_folder} \
                        --omamer_db ${omamerdb} \
                        ${ params.denovo.toString().toBoolean() ? "--denovo" : "" } \
                        --clusterer ${params.clusterer} \
                        -vv
    """
}


process omamer_run{
  label "process_single"
  tag "$proteome"

  publishDir params.hogmap_folder, mode: 'copy'

  input:
  tuple path(proteome), path(omamer_db), path(precomputed_hogmap_folder), val(ready)

  output:
  path "*.hogmap"

  script:
  """
    if [ -f ${precomputed_hogmap_folder}/${proteome}.hogmap ] ; then
        cp ${precomputed_hogmap_folder}/${proteome}.hogmap  ${proteome}.hogmap
    else
        omamer search -n 10 --db ${omamer_db} --query ${proteome} --out ${proteome}.hogmap
    fi
  """
}


process infer_roothogs{
  label "process_medium"
  
  publishDir params.temp_output, enabled: params.debug_enabled.toString().toBoolean()

  input:
    path hogmaps, stageAs: "hogmaps/*"
    path proteome_folder
    path splice_folder
    val  nr_species       // these two size the memory request (conf/base.config)
    val  proteome_bytes

  output:
    path "omamer_rhogs"
    path "gene_id_dic_xml.pickle"
    path "selected_isoforms" , optional: true
    path "protein_events_*.events", optional: true, emit: protein_events

  script:
    // mmseqs gets 60% of the task memory, at least 2 GB: below ~1.1 GB its prefilter stops with "Cannot fit
    // databases" even for a few sequences (with less task memory, e.g. a custom config, mmseqs can exceed it).
    // diamond gets the same (-M, not a hard limit)
    def clust_mem = task.memory ? "${Math.max(2048L, (task.memory.toMega() * 0.6) as long)}M" : null
    """
       fastoma-infer-roothogs  --proteomes ${proteome_folder} \
                               --hogmap hogmaps \
                               --splice ${splice_folder} \
                               --out-rhog-folder "omamer_rhogs" \
                               --min-sequence-length ${params.min_sequence_length} \
                               ${ params.denovo.toString().toBoolean() ? "--denovo" : "" } \
                               --clusterer ${params.clusterer} \
                               --mmseqs-threads ${task.cpus} \
                               ${ clust_mem ? "--mmseqs-split-memory-limit ${clust_mem}" : "" } \
                               ${ params.mmseqs_coverage != null ? "--mmseqs-coverage ${params.mmseqs_coverage}" : "" } \
                               ${ params.mmseqs_cov_mode != null ? "--mmseqs-cov-mode ${params.mmseqs_cov_mode}" : "" } \
                               ${ params.mmseqs_sensitivity != null ? "--mmseqs-sensitivity ${params.mmseqs_sensitivity}" : "" } \
                               ${ params.mmseqs_min_seq_id != null ? "--mmseqs-min-seq-id ${params.mmseqs_min_seq_id}" : "" } \
                               --diamond-threads ${task.cpus} \
                               ${ clust_mem ? "--diamond-memory-limit ${clust_mem}" : "" } \
                               ${ params.diamond_approx_id != null ? "--diamond-approx-id ${params.diamond_approx_id}" : "" } \
                               ${ params.diamond_member_cover != null ? "--diamond-member-cover ${params.diamond_member_cover}" : "" } \
                               ${ params.diamond_mutual_cover != null ? "--diamond-mutual-cover ${params.diamond_mutual_cover}" : "" } \
                               ${ params.protein_trace.toString().toBoolean() ? "--protein-trace" : "" } \
                               -vv
    """
}


process batch_roothogs{
  label "process_single"

  input:
    path rhogs
  
  output:
    path "rhogs_rest/*", optional: true, emit: rhogs_rest_batches
    path "rhogs_big/*" , optional: true, emit: rhogs_big_batches
  
  script:
    """
        fastoma-batch-roothogs --input-roothogs omamer_rhogs/ \
                               --out-big rhogs_big \
                               --out-rest rhogs_rest \
                               -vv
    """
}


process hog_big{
  cpus { 4 }
  memory { 
    def max_filesize = Utils.getMaxFileSize(rhogsbig)
    def mem_base = Utils.mem_cat( max_filesize, nr_species as int )
    return [6.GB, mem_base].max() * (params.memory_multiplier.toString() as BigDecimal) * task.attempt
  }
  time {
    def max_filesize = Utils.getMaxFileSize(rhogsbig)
    def time_base = Utils.time_cat(max_filesize, nr_species as int)
    return [2.h, time_base].max() * (params.time_multiplier.toString() as BigDecimal) * task.attempt 
  }

  publishDir path: params.temp_output, enabled: params.debug_enabled.toString().toBoolean(), pattern: "pickle_hogs"
  publishDir path: params.msa_folder, enabled: params.write_msas.toString().toBoolean(), pattern: "*fa"
  publishDir path: params.genetrees_folder, enabled: params.write_genetrees.toString().toBoolean(), pattern: "*nwk"
  publishDir path: params.genetrees_folder, enabled: params.write_genetrees.toString().toBoolean(), pattern: "*tsv"
  publishDir path: params.genetrees_folder, enabled: params.write_genetrees.toString().toBoolean(), pattern: "*tsv.gz"

  input:
    each path(rhogsbig)
    path species_tree
    val nr_species

  output:
    path "pickle_hogs"
    path "*.fa" , optional: true          // msa         if write True
    path "*.nwk" , optional: true  // gene trees  if write True
    path "*.tsv", optional: true
    path "*.tsv.gz", optional: true
    path "protein_events_*.events", optional: true, emit: protein_events

  script:
    """
        fastoma-infer-subhogs  --input-rhog-folder ${rhogsbig}  \
                               --species-tree ${species_tree} \
                               --output-pickles pickle_hogs \
                               --parallel  \
                               -vv \
                               --msa-filter-method ${params.filter_method} \
                               --gap-ratio-row ${params.filter_gap_ratio_row} \
                               --gap-ratio-col ${params.filter_gap_ratio_col} \
                               --number-of-samples-per-hog ${params.nr_repr_per_hog} \
                               ${ params.write_msas.toString().toBoolean() ? "--msa-write" : ""} \
                               ${ params.write_genetrees.toString().toBoolean() ? "--gene-trees-write" : ""} \
                               ${ params.disable_completeness_score.toString().toBoolean()   ? "--no-store-completeness-score" : "" } \
                               ${ params.disable_implied_losses_score.toString().toBoolean() ? "--no-store-implied-losses-score" : "" } \
                               ${ params.disable_tcs_score.toString().toBoolean()            ? "--no-store-tcs-score" : "" } \
                               ${ params.protein_trace.toString().toBoolean() ? "--protein-trace" : "" }
    """
}

process hog_rest{
  label "process_single"

  publishDir path: params.temp_output, enabled: params.debug_enabled.toString().toBoolean(), pattern: "pickle_hogs"
  publishDir path: params.msa_folder, enabled: params.write_msas.toString().toBoolean(), pattern: "*fa"
  publishDir path: params.genetrees_folder, enabled: params.write_genetrees.toString().toBoolean(), pattern: "*nwk"
  publishDir path: params.genetrees_folder, enabled: params.write_genetrees.toString().toBoolean(), pattern: "*tsv"
  publishDir path: params.genetrees_folder, enabled: params.write_genetrees.toString().toBoolean(), pattern: "*tsv.gz"

  input:
    each path(rhogsrest)
    path species_tree
  output:
    path "pickle_hogs"
    path "*.fa" , optional: true   // msa         if write True
    path "*.nwk" , optional: true  // gene trees  if write True
    path "*.tsv", optional: true
    path "*.tsv.gz", optional: true
    path "protein_events_*.events", optional: true, emit: protein_events
  script:
    """
        fastoma-infer-subhogs --input-rhog-folder ${rhogsrest}  \
                              --species-tree ${species_tree} \
                              --output-pickles pickle_hogs \
                              -vv \
                              --msa-filter-method ${params.filter_method} \
                              --gap-ratio-row ${params.filter_gap_ratio_row} \
                              --gap-ratio-col ${params.filter_gap_ratio_col} \
                              --number-of-samples-per-hog ${params.nr_repr_per_hog} \
                              ${ params.write_msas.toString().toBoolean() ? "--msa-write" : ""} \
                              ${ params.write_genetrees.toString().toBoolean() ? "--gene-trees-write" : ""} \
                              ${ params.disable_completeness_score.toString().toBoolean()   ? "--no-store-completeness-score" : "" } \
                              ${ params.disable_implied_losses_score.toString().toBoolean() ? "--no-store-implied-losses-score" : "" } \
                              ${ params.disable_tcs_score.toString().toBoolean()            ? "--no-store-tcs-score" : "" } \
                              ${ params.protein_trace.toString().toBoolean() ? "--protein-trace" : "" }
    """
}


process collect_subhogs{
  label "process_high"
  
  publishDir params.output_folder, mode: 'copy'

  input:
    path pickles, stageAs: "pickle_folders/?"
    path "gene_id_dic_xml.pickle"
    path rhogs
    path species_tree
    val  id_transform

  output:
    path "FastOMA_HOGs.orthoxml"
    path "OrthologousGroupsFasta"
    path "OrthologousGroups.tsv"
    path "RootHOGs.tsv"
    path "RootHOGsFasta"

  script:
    """
        fastoma-collect-subhogs --pickle-folder pickle_folders/ \
                                --roothogs-folder omamer_rhogs/ \
                                --gene-id-pickle-file gene_id_dic_xml.pickle \
                                --out FastOMA_HOGs.orthoxml \
                                --marker-groups-fasta OrthologousGroups.tsv \
                                --roothog-tsv RootHOGs.tsv \
                                --species-tree ${species_tree} \
                                --id-transform $id_transform \
                                -vv
    """
}

process protein_trace {
  label "process_single"
  publishDir params.output_folder, mode: 'copy'

  input:
    path proteome_folder
    path events, stageAs: "events/*"
    path roothogs_tsv
    val  id_transform

  output:
    path "protein_fates.tsv"
    path "protein_events.tsv.gz"
    path "protein_trace_summary.txt"

  script:
    """
        python -m FastOMA.protein_trace --proteomes ${proteome_folder} \
                                        --events events/ \
                                        --roothog-tsv ${roothogs_tsv} \
                                        --id-transform ${id_transform}
    """
}

process extract_pairwise_ortholog_relations {
  label "process_medium"
  publishDir params.output_folder, mode: 'copy'
  input:
    path orthoxml
    val nr_species
  output:
    path "orthologs.tsv.gz"
  script:
    """
        fastoma-helper -vv pw-rel --orthoxml $orthoxml \
                                  --out orthologs.tsv.gz \
                                  --type ortholog

    """
}


process fastoma_report {
  label "process_medium"

  publishDir params.output_folder, mode: 'copy'

  input:
    path notebook
    path orthoxml
    path proteome_folder
    path species_tree_checked

  output:
    path "report.ipynb"
    path "report.html"
    path "*.html"

  script:
    """
    if ! papermill --version ; then 
        >&2 echo "papermill dependency not found!"
        >&2 echo "Ensure you have installed fastoma with the 'report' feature\n (e.g. pip install fastoma[report])"
        exit 1
    fi
    papermill $notebook \
              report.ipynb \
              -p output_folder "./" \
              -p min_sequence_length ${params.min_sequence_length} \
              -p proteome_folder "$proteome_folder"

    jupyter nbconvert --to html report.ipynb
    """
}

// Helper function to detect input type
def detectInputType(input) {
    if (input.startsWith('http://') || input.startsWith('https://') || input.startsWith('ftp://')) {
        return 'url'
    } else if (input.endsWith('.tar.gz') || input.endsWith('.tgz') || input.endsWith('.zip')) {
        def archive=file(input)
        if (!archive.exists() || !archive.isFile()) {
            log.error "Input archive file does not exist: ${input}"
            exit 1
        }
        return 'archive'
    } else {
        def dir=file(input)
        if (!dir.exists() || !dir.isDirectory()) {
            log.error "Input directory does not exist: ${input}"
            exit 1
        }
        return 'directory'
    }
}

// Helper to prefer user-specified value if set, else derive from input_root
def resolveFolderParam(input_root_ch, param_value, default_subdir, required=true) {
    if (param_value) {
        return Channel.fromPath(param_value, type: 'dir', checkIfExists: true)
    } else {
        return resolveSubPath(input_root_ch, default_subdir, 'dir', required)
    }
}


//Resolve a subpath inside an input directory and return a path channel
def resolveSubPath(base_ch, subpath, type='dir', required=true) {
    base_ch.map { base ->
      def fullPath = "${base}/${subpath}"
      def targetFile =  file(fullPath)

      if (required) {
        if (type == 'dir' && (!targetFile.exists() || !targetFile.isDirectory())){
            log.error "Required directory not found: ${fullPath}"
            exit 1
        } else if (type == 'file' && (!targetFile.exists() || !targetFile.isFile())) {
            log.error "Required file not found: ${fullPath}"
            exit 1
        }
      }
      return targetFile
    }
}

// Resolve a single file (emit once)
def resolveFile(base_ch, filename, required=true) {
    resolveSubPath(base_ch, filename, 'file', required).first()
}


// handle deprecated parameters
def handleDeprecatedParameters() {
    if (params.input_folder && !params.input) {
        log.warn ""
        log.warn "╔══════════════════════════════════════════════════════════════╗"
        log.warn "║                    DEPRECATION WARNING                       ║"
        log.warn "║                                                              ║"
        log.warn "║  --input_folder is deprecated and has been removed.          ║"
        log.warn "║  Please use --input instead of --input_folder                ║"
        log.warn "║                                                              ║"
        log.warn "╚══════════════════════════════════════════════════════════════╝"
        log.warn ""
        exit 1
        
    } else if (params.input_folder && params.input) {
        log.error ""
        log.error "ERROR: Both --input_folder (deprecated) and --input specified."
        log.error "Please use only --input parameter."
        log.error ""
        exit 1
    }
}

workflow {
    handleDeprecatedParameters()

    // nf-schema prints the help message for --help, --help <parameter> and --helpFull
    // (validation.help.enabled), but does not stop the run
    if (params.help || params.containsKey('helpFull')) {
        exit 0
    }

    // Validate input parameters
    validateParameters()

    // Print parameter summary. nf-schema 2.x fails here if a single container is set for all processes
    // (the docker/singularity profiles), https://github.com/nextflow-io/nf-schema/issues/239; the
    // summary is only informational, so continue without it. Fixed in nf-schema 3.x (Nextflow >= 26.04).
    try {
        log.info paramsSummaryLog(workflow)
    } catch (Exception e) {
        log.warn "Could not print the parameter summary (possibly nf-schema issue #239): ${e}"
    }

    // Detect input type 
    def inputType = detectInputType(params.input)
    if (inputType == 'directory') {
        input_root = Channel.fromPath(params.input, type: 'dir', checkIfExists: true)

    } else if (inputType == 'url') {
        input_root = fetchRemoteData(Channel.value(params.input)).testDataDir

    } else if (inputType == 'archive') {
        input_root = extractLocalArchive(Channel.fromPath(params.input)).extractedDir
    }
    // Now resolve each folder
    proteome_folder = resolveFolderParam(input_root, params.proteome_folder, 'proteome')
    splice_folder   = resolveFolderParam(input_root, params.splice_folder, 'splice', false)
    hogmap_in       = resolveFolderParam(input_root, params.hogmap_in, 'hogmap_in', false)
    species_tree    = params.species_tree ?
                     Channel.fromPath(params.species_tree, type: 'file', checkIfExists: true).first() :
                     resolveFile(input_root, 'species_tree.nwk')
    proteomes = proteome_folder.flatMap { dir ->
        // Use file() to list files, don't create new channels
        def proteomeDir = file(dir.toString())
        // not listFiles(): for a symlinked folder it returns the link itself instead of the
        // folder's content (#83). Files.list() follows the link.
        def entries = java.nio.file.Files.list(proteomeDir).withCloseable { it.toList() }
        // skip hidden files, e.g. the ._<name> AppleDouble files of archives made on macOS
        def fastas = entries.findAll {
            !it.name.startsWith('.') && (it.name.endsWith('.fa') || it.name.endsWith('.fasta'))
        }
        if (!fastas) {
            // otherwise all later steps get no input and the run ends "successfully" after check_input
            error "No proteome files (*.fa or *.fasta) found in ${proteomeDir}"
        }
        return fastas
    }

    // Static channels
    // de-novo clustering does not use OMAmer: a placeholder, so that the (default: remote, 7.7 GB) db is
    // never staged
    omamerdb = params.denovo.toString().toBoolean() ?
                 Channel.fromPath("${projectDir}/assets/NO_OMAMER_DB", checkIfExists: true) : Channel.fromPath(params.omamer_db)
    notebook = Channel.fromPath("$workflow.projectDir/FastOMA/fastoma_notebook_stat.ipynb", type: "file", checkIfExists: true).first()

    // Run the pipeline
    (species_tree_checked, ready_input_check) = check_input(proteome_folder, hogmap_in, species_tree, omamerdb, splice_folder)
    if (params.denovo.toString().toBoolean()) {
        // no hogmaps; infer_roothogs clusters all proteins with mmseqs (after check_input succeeded)
        hogmaps = ready_input_check.map { [] }
    } else {
        omamer_input_channel = proteomes
            .combine(omamerdb)
            .combine(hogmap_in)
            .combine(ready_input_check)
        hogmaps = omamer_run(omamer_input_channel).collect()
    }
    nr_species = proteomes.count()
    proteome_bytes = proteomes.map { f -> f.size() }.sum()

    (omamer_rhogs, gene_id_dic_xml, ready_infer_roothogs) = infer_roothogs(hogmaps, proteome_folder, splice_folder,
                                                                           nr_species, proteome_bytes)

    (rhogs_rest_batches, rhogs_big_batches) = batch_roothogs(omamer_rhogs)

    (pickle_big_rhog, msa_out_big, genetrees_out_rest) = hog_big(rhogs_big_batches.flatten(), species_tree_checked, nr_species)
    (pickle_rest_rhog,  msas_out_rest, genetrees_out_test) = hog_rest(rhogs_rest_batches.flatten(), species_tree_checked)
    channel.empty().concat(pickle_big_rhog, pickle_rest_rhog).set{ all_rhog_pickle }

    (orthoxml_file, OrthologousGroupsFasta, OrthologousGroups_tsv, rootHOGs_tsv)  = collect_subhogs(all_rhog_pickle.collect(), gene_id_dic_xml, omamer_rhogs, species_tree_checked, params.fasta_header_id_transformer)
    if (params.protein_trace.toString().toBoolean()) {
        channel.empty()
            .concat(infer_roothogs.out.protein_events, hog_big.out.protein_events, hog_rest.out.protein_events)
            .flatten()
            .collect()
            .set { all_protein_events }
        protein_trace(proteome_folder, all_protein_events, rootHOGs_tsv, params.fasta_header_id_transformer)
    }
    c = nr_species.branch{ n->
        TRUE: (n<=25 || params.force_pairwise_ortholog_generation.toString().toBoolean())
        FALSE: n>25
    }
    extract_pairwise_ortholog_relations(orthoxml_file, c.TRUE)
    fastoma_report(notebook, orthoxml_file, proteome_folder, species_tree_checked)


  workflow.onComplete = {
    def String report = ( params.report.toString().toBoolean() ? "\nNextflow report : ${params.statsdir}" : "");
    println ""
    println "Completed at    : $workflow.complete"
    println "Duration        : $workflow.duration"
    println "Processes       : $workflow.workflowStats.succeedCount (success), $workflow.workflowStats.failedCount (failed)"
    println "Output in       : $params.output_folder" + report
    println ( workflow.success ? "Done!" : "Oops .. something went wrong" )
  }
}

