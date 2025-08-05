import pandas as pd

configfile: "config/config.yaml"
metadata = pd.read_csv(config["paths"]["metadata"])
output_dir = config["paths"]["output_dir"]

samples = metadata["sample"].tolist()
sample_info = {row["sample"]: row for _, row in metadata.iterrows()}

rule all:
    input:
        expand(f"{output_dir}/r_analysis/qc_report.pdf"),
        expand(f"{output_dir}/fastqc/{{sample}}_raw.html", sample=samples),
        expand(f"{output_dir}/fastqc/{{sample}}_clean.html", sample=samples),
        expand(f"{output_dir}/scdblfinder/{{sample}}_seurat.rds", sample=samples)

rule fastqc_raw:
    input:
        lambda wildcards: f"{sample_info[wildcards.sample]['fastq_path']}/{wildcards.sample}_R1.fastq.gz",
        lambda wildcards: f"{sample_info[wildcards.sample]['fastq_path']}/{wildcards.sample}_R2.fastq.gz"
    output:
        html = f"{output_dir}/fastqc/{{sample}}_raw.html"
    shell:
        "fastqc {input} -o {output_dir}/fastqc"

rule cellranger:
    input:
        lambda wildcards: sample_info[wildcards.sample]["fastq_path"]
    output:
        f"{output_dir}/cellranger/{{sample}}/outs/filtered_feature_bc_matrix.h5"
    params:
        id = lambda wildcards: wildcards.sample,
        genome = lambda wildcards: config["genomes"][sample_info[wildcards.sample]["species"]]
    shell:
        "cellranger count --id={params.id} --transcriptome={params.genome} "
        "--fastqs={input} --sample={params.id} --localcores=8 --localmem=64"

rule cellbender:
    input:
        f"{output_dir}/cellranger/{{sample}}/outs/raw_feature_bc_matrix.h5"
    output:
        f"{output_dir}/cellbender/{{sample}}/cleaned_count.h5"
    shell:
        "cellbender remove-background --input {input} --output {output} "
        "--cuda --expected-cells auto"

rule fastqc_cleaned:
    input:
        f"{output_dir}/cellbender/{{sample}}/cleaned_count.h5"
    output:
        html = f"{output_dir}/fastqc/{{sample}}_clean.html"
    shell:
        "fastqc {input} -o {output_dir}/fastqc"

rule scdblfinder:
    input:
        h5 = f"{output_dir}/cellbender/{{sample}}/cleaned_count.h5"
    output:
        rds = f"{output_dir}/scdblfinder/{{sample}}_seurat.rds"
    params:
        species = lambda wildcards: sample_info[wildcards.sample]["species"]
    shell:
        "Rscript scripts/run_scdblfinder.R {input.h5} {output.rds} {params.species}"

rule run_r_analysis:
    input:
        counts = expand(f"{output_dir}/scdblfinder/{{sample}}_seurat.rds", sample=samples)
    output:
        f"{output_dir}/r_analysis/qc_report.pdf"
    shell:
        "Rscript {config[paths][r_script]} {input}"
