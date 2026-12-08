#!/usr/bin/env nextflow
// Welcome to the Nanopore Demultiplexing Pipeline (ndp)!
// Only use in the activated ndp conda environment!

nextflow.enable.dsl=2

process filtering {
    publishDir "${launchDir.resolve(params.outdir.toString()).normalize()}/01_filtered_reads", mode: 'copy', pattern: '*.fastq'

    input:
    path reads

    output:
    path "f_${reads}"

    script:
    """
    NanoFilt -l ${params.min_length} --maxlength ${params.max_length} -q ${params.min_quality} "${reads}" > "f_${reads}"
    """
}

process bed {
    publishDir "${launchDir.resolve(params.outdir.toString()).normalize()}/02_bed_files", mode: 'copy', pattern: '*.bed*'

    input:
    path reads
    path primers
    val mismatch_limit
    val trim_range
    val bed_suffix

    output:
    path "${reads.baseName}.${bed_suffix}"

    script:
    """
    seqkit amplicon -m ${mismatch_limit} -p "${primers}" -r ${trim_range} "${reads}" --bed > "${reads.baseName}.${bed_suffix}"
    """
}

process split_bed {
    publishDir "${launchDir.resolve(params.outdir.toString()).normalize()}/03_split_bed_files", mode: 'copy', pattern: '*.bed'

    input:
    path reads

    output:
    path '*.bed'

    script:
    """
    python3 "${projectDir}/0_scripts/split_bed_files.py" "${reads}" "${reads.baseName}_bar"
    """
}

process generate_fastq {
    publishDir "${launchDir.resolve(params.outdir.toString()).normalize()}", mode: 'copy', pattern: '*/*.fastq'

    input:
    path reads
    val bed_pattern

    output:
    path '*/*.fastq'

    script:
    def outdir = launchDir.resolve(params.outdir.toString()).normalize()
    """
    python3 "${projectDir}/0_scripts/extract_quality.py" "${outdir}/01_filtered_reads/" "${outdir}/03_split_bed_files/${bed_pattern}" -o ./04_final_fastqs
    """
}

process emu {
    publishDir "${launchDir.resolve(params.outdir.toString()).normalize()}", mode: 'copy', pattern: '*/*/*.tsv'
    errorStrategy 'ignore'
    cpus { params.threads as int }

    input:
    path reads
    val database_dir

    output:
    path '*/*/*.tsv'

    script:
    def keep_files = params.keep_files.toString().toBoolean() ? '--keep-files' : ''
    def keep_assignments = params.keep_assignments.toString().toBoolean() ? '--keep-read-assignments' : ''
    def keep_counts = params.keep_counts.toString().toBoolean() ? '--keep-counts' : ''
    """
    export EMU_DATABASE_DIR="${database_dir}"
    emu abundance "${reads}" --min-abundance ${params.min_abundance} --threads ${task.cpus} --output-dir "./05_emu_abundance/emu_${reads.baseName}" ${keep_files} ${keep_assignments} ${keep_counts}
    """
}


process collect_abundance_tables {
    publishDir "${launchDir.resolve(params.outdir.toString()).normalize()}/06_abundance_tables", mode: 'copy', pattern: '*.tsv'

    input:
    path abundance_tables, stageAs: 'input_tables/*'

    output:
    path '*.tsv'

    script:
    """
    cp -- input_tables/*.tsv ./
    """
}


process merge_abundance_tables {
    publishDir "${launchDir.resolve(params.outdir.toString()).normalize()}", mode: 'copy', pattern: '07_emu-combined-*.tsv'

    input:
    path abundance_tables, stageAs: 'input_tables/*'

    output:
    path '07_emu-combined-tax_id.tsv'
    path '07_emu-combined-tax_id-counts.tsv', optional: true

    script:
    def merge_counts = params.keep_counts.toString().toBoolean() ? 'true' : 'false'
    """
    mkdir merge_input

    # Emu derives sample names from filenames. Normalize only temporary
    # input names so threshold-specific and standard tables use the same
    # sample naming convention. The collected original tables stay intact.
    for table in input_tables/*.tsv; do
        name=\${table##*/}
        sample=\${name%_rel-abundance*}
        ln -s "../\$table" "merge_input/\${sample}_rel-abundance.tsv"
    done

    emu combine-outputs merge_input tax_id
    mv merge_input/emu-combined-tax_id.tsv ./07_emu-combined-tax_id.tsv

    if ${merge_counts}; then
        emu combine-outputs merge_input tax_id --counts
        mv merge_input/emu-combined-tax_id-counts.tsv ./07_emu-combined-tax_id-counts.tsv
    fi
    """
}

workflow {
    if (params.help.toString().toBoolean()) {
        log.info '''
        SWISS-TPH NANOPORE DEMULTIPLEXING PIPELINE

        Usage:
          nextflow run main.nf --reads 'data/*.fastq' --mode 2bc --outdir results

        Required:
          --reads             Input FASTQ file or quoted glob (*.fastq)
          --mode              1bc | 1bc-degenerate | 2bc | 2bc-degenerate

        General:
          --outdir            Output directory (results)
          --min_length        Minimum read length (1300)
          --max_length        Maximum read length (1800)
          --min_quality       Minimum mean read quality (9)

        Demultiplexing and trimming:
          --mismatches        Override mode default (1 classic, 5 degenerate)
          --trim_range        Override mode default (33:-21 or 33:-33)
          --barcodes          Custom SeqKit primer definition TSV

        Emu:
          --database          Custom Emu database directory
          --min_abundance     Minimum abundance (0.01)
          --threads           CPUs per Emu task (16)
          --keep_files        Retain Emu intermediate files (true)
          --keep_assignments  Retain Emu read assignments (true)
          --keep_counts       Retain and merge Emu estimated counts (true)
          --skip_emu          Stop after FASTQ extraction (false)

        Examples:
          nextflow run main.nf --reads 'data/*.fastq' --mode 1bc-degenerate
          nextflow run main.nf --reads 'data/*.fastq' --mode 2bc --threads 4
          nextflow run main.nf --reads 'data/*.fastq' --mode 2bc --skip_emu
        '''.stripIndent()
        return
    }

    def modes = [
        '1bc': [
            barcodes: '1bc.tab', mismatches: 1, trim_range: '33:-21',
            bed_suffix: 'bed', bed_pattern: '*_bar_???.bed'
        ],
        '1bc-degenerate': [
            barcodes: '1bc_degen.tab', mismatches: 5, trim_range: '33:-21',
            bed_suffix: 'bed', bed_pattern: '*_bar_???.bed'
        ],
        '2bc': [
            barcodes: '2bc.tab', mismatches: 1, trim_range: '33:-33',
            bed_suffix: 'bed2bc', bed_pattern: '*_bar_*R*.bed'
        ],
        '2bc-degenerate': [
            barcodes: '2bc_degen.tab', mismatches: 5, trim_range: '33:-33',
            bed_suffix: 'bed2bc', bed_pattern: '*_bar_*R*.bed'
        ]
    ]

    if (!params.reads) {
        error 'Missing --reads. Supply a FASTQ file or a quoted glob.'
    }
    if (!modes.containsKey(params.mode)) {
        error "Invalid or missing --mode. Choose: ${modes.keySet().join(', ')}"
    }
    if (!params.outdir || !params.outdir.toString().trim()) {
        error 'Output directory (--outdir) must not be empty.'
    }

    def selected = modes[params.mode]
    def mismatches = params.mismatches != null ? params.mismatches : selected.mismatches
    def trim_range = params.trim_range != null ? params.trim_range.toString() : selected.trim_range
    def barcode_path = params.barcodes != null ? launchDir.resolve(params.barcodes.toString()).normalize() : projectDir.resolve("0_scripts/${selected.barcodes}")
    def database_dir = params.database != null ? launchDir.resolve(params.database.toString()).normalize() : projectDir.resolve('0_emu_db')
    def outdir = launchDir.resolve(params.outdir.toString()).normalize()

    def integer_params = [min_length: params.min_length, max_length: params.max_length, mismatches: mismatches, threads: params.threads]
    integer_params.each { key, value ->
        if (!(value.toString() ==~ /[0-9]+/)) {
            error "--${key} must be a non-negative integer."
        }
    }
    if ((params.min_length as int) < 1 || (params.max_length as int) < (params.min_length as int)) {
        error 'Require 1 <= --min_length <= --max_length.'
    }
    if ((params.threads as int) < 1) {
        error '--threads must be at least 1.'
    }
    if (!(params.min_quality.toString() ==~ /[0-9]+(?:\.[0-9]+)?/)) {
        error '--min_quality must be a non-negative number.'
    }
    if (!(params.min_abundance.toString() ==~ /[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?/) || (params.min_abundance as double) > 1) {
        error '--min_abundance must be a number between 0 and 1.'
    }
    if (!(trim_range ==~ /-?[1-9][0-9]*:-?[1-9][0-9]*/)) {
        error '--trim_range must contain two non-zero integer coordinates, e.g. 33:-21.'
    }
    [keep_files: params.keep_files, keep_counts: params.keep_counts, keep_assignments: params.keep_assignments, skip_emu: params.skip_emu].each { key, value ->
        if (!(value.toString().toLowerCase() in ['true', 'false'])) {
            error "--${key} must be true or false."
        }
    }
    if (!java.nio.file.Files.isRegularFile(barcode_path)) {
        error "Barcode file not found: ${barcode_path}"
    }
    if (!params.skip_emu.toString().toBoolean()) {
        if (!java.nio.file.Files.isDirectory(database_dir)) {
            error "Emu database directory not found: ${database_dir}"
        }
        if (!java.nio.file.Files.isRegularFile(database_dir.resolve('species_taxid.fasta')) || !java.nio.file.Files.isRegularFile(database_dir.resolve('taxonomy.tsv'))) {
            error "Emu database requires species_taxid.fasta and taxonomy.tsv: ${database_dir}"
        }
    }

    log.info """
        ==========================================
        SWISS-TPH NANOPORE DEMULTIPLEXING PIPELINE
        ==========================================
        Reads:           ${params.reads}
        Output:          ${outdir}
        Mode:            ${params.mode}
        Barcode file:    ${barcode_path}
        Read lengths:    ${params.min_length}-${params.max_length}
        Minimum quality: ${params.min_quality}
        Mismatches:      ${mismatches}
        Trim range:      ${trim_range}
        Emu database:    ${database_dir}
        Emu threads:     ${params.threads}
        Skip Emu:        ${params.skip_emu}
        ==========================================
        HAVE FUN :)
    """.stripIndent()

    def reads_ch = channel.fromPath(params.reads, checkIfExists: true, type: 'file').map { input_file ->
        if (!input_file.name.endsWith('.fastq')) {
            error "Expected uncompressed .fastq input: ${input_file}"
        }
        input_file
    }
    filtering(reads_ch)
    def filtered_reads_ch = filtering.out

    bed(filtered_reads_ch, channel.value(barcode_path), mismatches, trim_range, selected.bed_suffix)
    def bed_reads_ch = bed.out

    split_bed(bed_reads_ch.flatMap())
    def split_bed_ch = split_bed.out

    generate_fastq(split_bed_ch.collect(), selected.bed_pattern)
    def generate_fastq_ch = generate_fastq.out

    if (!params.skip_emu.toString().toBoolean()) {
        emu(generate_fastq_ch.flatMap(), database_dir.toString())


        def abundance_tables_ch = emu.out.map { tables ->
            def files = tables instanceof Collection ? tables : [tables]
            def requested_threshold = params.min_abundance.toString().toDouble()
            def threshold_tables = files.findAll { table ->
                table.name.contains('_rel-abundance-threshold-') && table.name.endsWith('.tsv')
            }
            def matching_tables = threshold_tables.findAll { table ->
                def match = table.name =~ /_rel-abundance-threshold-([0-9.eE+-]+)\.tsv$/
                match.find() && match.group(1).toDouble() == requested_threshold
            }
            if (matching_tables.size() == 1 && threshold_tables.size() == 1) {
                return matching_tables[0]
            }
            if (threshold_tables) {
                error "Unexpected Emu threshold table(s) for --min_abundance ${params.min_abundance}: ${threshold_tables*.name}"
            }

            def standard_tables = files.findAll { it.name.endsWith('_rel-abundance.tsv') }
            if (standard_tables.size() != 1) {
                error "Expected one Emu abundance table, found: ${files*.name}"
            }
            log.warn "No separate threshold table for ${standard_tables[0].name}; using Emu's standard abundance table."
            return standard_tables[0]
        }

        collect_abundance_tables(abundance_tables_ch.collect())
        if (!params.keep_counts.toString().toBoolean()) {
            log.warn 'Skipping the merged counts table because --keep_counts is false.'
        }
        merge_abundance_tables(collect_abundance_tables.out)
    }
}
