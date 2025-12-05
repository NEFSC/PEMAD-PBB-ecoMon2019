configfile: "config.yaml"

with open("sampleIDs.tsv", "r") as infile:
    samples = infile.read().splitlines()

rule all:
    input:
       "02_taxonomic_assignment/summary.tsv"

rule make_tree:
    shell:
        """
        mkdir 03_phylo
        cut -f1,19,21 02_taxonomic_assignment/curated_taxonomy.tsv | grep Keep > 03_phylo/names.tsv
        python3 scripts/get_seqs.py --fasta tax_sequences_chris.fasta --subset <(cut -f1 03_phylo/names.tsv) --out 03_phylo/query.fa
        muscle -align 03_phylo/query.fa -output 03_phylo/query_aligned.fa
        fasttree -nt 03_phylo/query_aligned.fa > 03_phylo/query_aligned.tre
        python3 scripts/replace_treenames.py --tree 03_phylo/query_aligned.tre --relate 03_phylo/names.tsv --out 03_phylo/query_aligned_namesFixed.tree
        """

rule cutadapt:
    input:
        f = "00_reads/{id}_R1_001.fastq.gz",
        r = "00_reads/{id}_R2_001.fastq.gz"
    output:
        f = "01_trimmed/{id}_R1_001.fastq.gz",
        r = "01_trimmed/{id}_R2_001.fastq.gz"
    conda:
        "envs/biopython.yaml"
    params:
        fastqc_module = config["fastqc_module"]
    resources:
        ntasks=4,
        mem_mb=10000,
        runtime=24000,
        slurm_partition="standard"
    shell:
        """
        mkdir -p 01_trimmed
        mkdir -p 01_trimmed/qc_before
        mkdir -p 01_trimmed/qc_after
        module load {params.fastqc_module}
        fastqc {input.f} -o 01_trimmed/qc_before
        fastqc {input.r} -o 01_trimmed/qc_before
        cutadapt  -g ACTGGGATTAGATACCCC -G TAGAACAGGCTCCTCTAG -o {output.f} -p {output.r} {input.f} {input.r}
        fastqc {output.f} -o 01_trimmed/qc_after
        fastqc {output.r} -o 01_trimmed/qc_after
        """

rule dada2:
    input:
        expand("01_trimmed/{id}_R2_001.fastq.gz", id=samples)
    output:
        "tax_sequences_chris.fasta"
    resources:
        ntasks=20,
        mem_mb=50000,
        runtime=24000,
        slurm_partition="standard"
    params:
        R_module = config["R_module"]
    shell:
        """         
        module load {params.R_module}
        Rscript scripts/dada2.r
        touch {output}
        """

rule qiime2_classify:
    input:
        r = "tax_sequences_chris.fasta"
    output:
        "02_taxonomic_assignment/qiime/assigned/taxonomy.tsv"
    threads:
        4
    resources:
        mem_mb=12000,
        runtime=12000
    conda:
        "envs/qiime2-amplicon-2024.5.yaml"
    params:
        qiime_db = config["qiime_db"]
    shell:
        """
        mkdir -p 02_taxonomic_assignment/qiime/
        qiime tools import --input-path {input.r} \
          --output-path 02_taxonomic_assignment/qiime/asv.qza \
          --type 'FeatureData[Sequence]'
        qiime feature-classifier classify-sklearn \
          --i-classifier {params.qiime_db} \
          --i-reads 02_taxonomic_assignment/qiime/asv.qza \
          --o-classification 02_taxonomic_assignment/qiime/assigned.qza
        qiime metadata tabulate --m-input-file 02_taxonomic_assignment/qiime/assigned.qza --o-visualization 02_taxonomic_assignment/qiime/assigned.qzv
        qiime tools export --input-path 02_taxonomic_assignment/qiime/assigned.qza --output-path 02_taxonomic_assignment/qiime/assigned
        sed -i -e 's/;NA;NA;NA;NA\t/\t/g' -e 's/;NA;NA;NA\t/\t/g' -e 's/;NA;NA\t/\t/g' -e 's/;NA\t/\t/g' 02_taxonomic_assignment/qiime/assigned/taxonomy.tsv
        """

rule blast_classify:
    input:
        q = "tax_sequences_chris.fasta",
    params:
        blast_db = config["blast_db"],
        blast_module = config["blast_module"],
        pbi = config["perfect_blastID"],
        pbc = config["perfect_blastCov"],
        ibi = config["imperfect_blastID"],
        ibc = config["imperfect_blastCov"]
    output:
        perfect = "02_taxonomic_assignment/blast/blast100/hits.tsv",
        imperfect = "02_taxonomic_assignment/blast/blast90/hits.tsv"
    threads:
        8
    resources:
        mem_mb=32000,
        runtime=100
    shell:
        """
        module load {params.blast_module}
        mkdir -p 02_taxonomic_assignment/blast/blast100
        mkdir -p 02_taxonomic_assignment/blast/blast90
        blastn -db {params.blast_db} \
          -query {input.q} -out  02_taxonomic_assignment/blast/hits.tsv \
          -outfmt '6 qseqid sseqid pident evalue length qlen slen qstart qend sstart send sseq' \
          -num_threads 8
        python scripts/blast_parse.py --in 02_taxonomic_assignment/blast/hits.tsv --out {output.perfect} --pid {params.pbi} --pcov {params.pbc} --covtype Q
        python scripts/blast_parse.py --in 02_taxonomic_assignment/blast/hits.tsv --out {output.imperfect} --pid {params.ibi} --pcov {params.ibc} --covtype Q
        """

rule kraken2:
    input:
        q="tax_sequences_chris.fasta",
    output:
        "02_taxonomic_assignment/kraken2/assignment.tsv"
    resources:
        ntasks=5,
        cpus_per_task=4,
        mem_mb=10000,
        runtime=240000
    conda:
        "envs/kraken2-2.1.3.yaml"
    params:
        kraken_path = config["kraken_db"]
    shell:
        """
        mkdir -p 02_taxonomic_assignment/kraken2
        kraken2 --db {params.kraken_path} {input.q} --use-names > 02_taxonomic_assignment/kraken2/assignment.tsv
        """

rule mothur_classify:
    input:
        q = "tax_sequences_chris.fasta",
    output:
        "02_taxonomic_assignment/mothur/tax_sequences_chris.taxTable_mothurFormat.wang.taxonomy"
    conda:
        "envs/mothur-1.48.0.yaml"
    threads:
        8
    resources:
        mem_mb=32000,
        runtime=10000
    params:
        mothur_db = config["mothur_db"],
        mothur_tax = config["mothur_tax"]
    shell:
        """
        mkdir -p 02_taxonomic_assignment/mothur
        mothur "#classify.seqs(fasta={input.q}, reference={params.mothur_db}, taxonomy={params.mothur_tax}, processors=4)"
        mv *mothur* 02_taxonomic_assignment/mothur
        """

rule dada2_assign:
    input:
        q="tax_sequences_chris.fasta",
    resources:
        runtime=10000,
        mem_mb=12000
    output:
        "02_taxonomic_assignment/dada2/taxonomy_assignments.tsv"
    params:
        r_mod=config["R_module"],
        dada2_db=config["dada2_db"]
    shell:
        """
        mkdir -p 02_taxonomic_assignment/dada2
        module load {params.r_mod}
        Rscript scripts/dada2_assignment.R --database {params.dada2_db} 
        """

rule combine_assignments:
    input:
        qiime = "02_taxonomic_assignment/qiime/assigned/taxonomy.tsv",
        mothur = "02_taxonomic_assignment/mothur/tax_sequences_chris.taxTable_mothurFormat.wang.taxonomy",
        dada2 = "02_taxonomic_assignment/dada2/taxonomy_assignments.tsv",
        kraken2 = "02_taxonomic_assignment/kraken2/assignment.tsv",
        blast_p = "02_taxonomic_assignment/blast/blast100/hits.tsv",
        blast_i = "02_taxonomic_assignment/blast/blast90/hits.tsv"
    output:
        "02_taxonomic_assignment/summary.tsv"
    params:
        taxa=config["taxa"]
    shell:
        """
        python scripts/combine_assignments.py \
          --qiime {input.qiime} \
          --blast_perfect {input.blast_p} \
          --blast_imperfect {input.blast_i} \
          --kraken {input.kraken2} \
          --dada {input.dada2} \
          --mothur {input.mothur} \
          --taxa {params.taxa} \
          --out {output} \
          --abundance otutable_chris.txt
        """

