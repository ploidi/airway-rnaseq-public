FROM bioconductor/bioconductor_docker:RELEASE_3_22
RUN apt-get update && apt-get install -y --no-install-recommends python3 && rm -rf /var/lib/apt/lists/*
RUN Rscript -e 'BiocManager::install(c("airway","DESeq2","SummarizedExperiment"), ask=FALSE, update=FALSE)'
WORKDIR /app
COPY scripts/ scripts/
COPY tests/ tests/
CMD ["bash","-c","Rscript scripts/run_airway.R results/airway && python3 scripts/validate_results.py results/airway"]

