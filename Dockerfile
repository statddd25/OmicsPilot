FROM python:3.12-slim-trixie AS python
ENV PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 PIP_NO_CACHE_DIR=1 \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HOME=/home/omics
RUN apt-get update && apt-get install -y --no-install-recommends libgomp1 fonts-noto-cjk \
    && rm -rf /var/lib/apt/lists/* && useradd --create-home --uid 10001 omics
WORKDIR /app
COPY requirements.txt .
RUN python -m pip install -r requirements.txt && python -m pip check
COPY app.py pipeline.py visuals.py ./
COPY engine/ engine/
COPY .streamlit/config.toml .streamlit/config.toml
COPY examples/ examples/
USER omics
EXPOSE 8501
HEALTHCHECK --interval=20s --timeout=5s --start-period=30s CMD python -c "from urllib.request import urlopen; urlopen('http://localhost:8501/_stcore/health',timeout=3)"
CMD ["python","-m","streamlit","run","app.py","--server.address=0.0.0.0","--server.port=8501"]

FROM python AS full
USER root
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends r-base r-base-dev \
    r-cran-biocmanager r-cran-remotes r-cran-rcpp r-cran-xml r-cran-ggplot2 r-cran-data.table \
    r-cran-curl r-cran-httr r-cran-rcpparmadillo r-cran-rsqlite r-cran-igraph \
    libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev libfreetype6-dev \
    libpng-dev libjpeg-dev libtiff-dev libharfbuzz-dev libfribidi-dev libhdf5-dev \
    libglpk-dev libgsl-dev libgit2-dev libbz2-dev liblzma-dev libzstd-dev libicu-dev \
    libudunits2-dev libgdal-dev libmagick++-dev cmake make g++ git pkg-config \
    && rm -rf /var/lib/apt/lists/*
RUN Rscript --vanilla engine/install.R limma geo opls gsea immune ora
USER omics
RUN Rscript --vanilla engine/specialist.R check
