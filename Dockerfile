FROM rocker/r-ver:4.3.1

RUN apt-get update && apt-get install -y \
    python3 \
    python3-pip \
    fastqc \
    wget \
    unzip \
    build-essential \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libhdf5-dev

RUN pip3 install snakemake cellbender

RUN R -e "install.packages('BiocManager')"
RUN R -e "BiocManager::install(c('Seurat', 'scDblFinder', 'SingleCellExperiment', 'patchwork','SeuratDisk'))"
RUN R -e "install.packages(c('ggplot2','scCustomize'))"

# Add cellranger manually if necessary
# You would need to ADD or COPY the extracted binary into /opt and add to PATH
# Example:
# COPY cellranger-7.2.0 /opt/cellranger
# ENV PATH="/opt/cellranger:$PATH"
