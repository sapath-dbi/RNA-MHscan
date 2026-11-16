FROM mambaorg/micromamba:1.5-jammy

COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/rna-mhscan
WORKDIR /opt/rna-mhscan
RUN micromamba install -y -n base -c conda-forge -c bioconda \
        python=3.11 pysam pyyaml samtools bwa pytest && \
    micromamba run -n base pip install --no-deps . && \
    micromamba clean -a -y

ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "rna-mhscan"]
CMD ["--help"]
