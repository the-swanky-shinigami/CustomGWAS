FROM rocker/r2u:24.04

ARG TARGETARCH
ARG PLINK_NG_COMMIT=8407d13f7c4c87750b2e468b522f4a1fb53517a7
ARG FAST3_ARM_SHA256=e0638c7c09e0f9d882574425bc322b61b1b0e2535a27e32b142032a4efc8e71f

ENV DEBIAN_FRONTEND=noninteractive
ENV VENV_PATH=/opt/customgwas-venv
ENV FAST3_ENV=/opt/fast3-env

# Core system dependencies + GEMMA (0.98.5) + PLINK2 + GNU time (/usr/bin/time -v)
# Also align r-base-core before any bspm/r2u Rscript session runs to prevent shared library ABI skew.
RUN apt-get update && apt-get install -y --no-install-recommends \
    r-base-core \
    r-base-dev \
    python3 \
    python3-pip \
    python3-venv \
    python3-dev \
    build-essential \
    git \
    curl \
    bzip2 \
    unzip \
    ca-certificates \
    openjdk-17-jre-headless \
    libopenblas-dev \
    liblapack-dev \
    libxml2-dev \
    libssl-dev \
    libcurl4-openssl-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    zlib1g-dev \
    libzstd-dev \
    pkg-config \
    bcftools \
    gemma \
    plink2 \
    time \
    && rm -rf /var/lib/apt/lists/*

# Build genuine PLINK 1.9 (v1.90) from chrchang/plink-ng (Ubuntu arm64 'plink' APT is legacy v1.07)
RUN git clone --depth 1 https://github.com/chrchang/plink-ng.git /tmp/plink-ng \
    && cd /tmp/plink-ng \
    && git fetch --depth 1 origin "$PLINK_NG_COMMIT" \
    && git checkout "$PLINK_NG_COMMIT" \
    && make -C 1.9 -j"$(nproc)" \
        CFLAGS="-Wall -O2 -I../2.0/simde" \
        CXXFLAGS="-Wall -O2 -I../2.0/simde" \
        ZLIB="-lz" \
        BLASFLAGS="-llapack -lopenblas" \
    && install -m 755 /tmp/plink-ng/1.9/plink /usr/local/bin/plink \
    && rm -rf /tmp/plink-ng

COPY requirements.txt /tmp/requirements.txt
RUN python3 -m venv "$VENV_PATH" \
    && "$VENV_PATH/bin/python" -m pip install --no-cache-dir --upgrade pip setuptools wheel \
    && "$VENV_PATH/bin/python" -m pip install --no-cache-dir -r /tmp/requirements.txt

ENV PATH="$VENV_PATH/bin:$PATH"

# Install CRAN/GitHub R packages for BLINK, FarmCPUpp, mrMLM in base R
COPY docker/install_r_packages.R /tmp/install_r_packages.R
RUN Rscript /tmp/install_r_packages.R

# Install Fast3VmrMLM v3.0 in an isolated native R 4.3.3 micromamba env (matches binary ABI)
RUN set -eux; \
    ARCH_MM=$([ "${TARGETARCH:-arm64}" = "amd64" ] && echo "linux-64" || echo "linux-aarch64"); \
    curl -Ls "https://micro.mamba.pm/api/micromamba/${ARCH_MM}/latest" | tar -xvj -C /usr/local/bin --strip-components=1 bin/micromamba; \
    micromamba create -y -q -p "$FAST3_ENV" -c conda-forge \
      "r-base=4.3.3" r-recommended r-rcpp "r-rcppparallel=5.1.9" \
      r-rcpparmadillo r-data.table r-mass r-openxlsx r-bh r-matrix \
      c-compiler cxx-compiler zlib pkg-config; \
    micromamba clean -a -y; \
    if [ "${TARGETARCH:-arm64}" = "amd64" ]; then \
      FAST3_URL="https://github.com/YuanmingZhang65/Fast3VmrMLM/releases/download/Fast3VmrMLM_v3.0/Fast3VmrMLM_Linux_3.0.zip"; \
    else \
      FAST3_URL="https://raw.githubusercontent.com/YuanmingZhang65/Fast3VmrMLM/main/Fast3VmrMLM_Linux_arm_3.0.zip"; \
    fi; \
    curl -fSL -o /tmp/Fast3VmrMLM.zip "$FAST3_URL"; \
    if [ "${TARGETARCH:-arm64}" = "arm64" ]; then \
      echo "${FAST3_ARM_SHA256}  /tmp/Fast3VmrMLM.zip" | sha256sum -c -; \
    fi; \
    mkdir -p /tmp/fast3_pkg && unzip -q /tmp/Fast3VmrMLM.zip -d /tmp/fast3_pkg; \
    micromamba run -p "$FAST3_ENV" Rscript -e "options(repos=c(CRAN='https://cloud.r-project.org')); install.packages(c('BEDMatrix', 'pgenlibr')); install.packages('/tmp/fast3_pkg/Fast3VmrMLM', repos=NULL, type='source'); library(Fast3VmrMLM); cat('Fast3VmrMLM loaded:', as.character(packageVersion('Fast3VmrMLM')), '\n')"; \
    rm -rf /tmp/Fast3VmrMLM.zip /tmp/fast3_pkg

ENV FAST3_RSCRIPT=/opt/fast3-env/bin/Rscript

# Write reproducibility locks for installed tools & packages
RUN { \
      echo "=== PLINK 1.9 ==="; plink --version; \
      echo "=== PLINK2 ==="; plink2 --version; \
      echo "=== GEMMA ==="; gemma -h | head -n 4; \
      echo "=== JAVA ==="; java -version 2>&1; \
      echo "=== BASE R ==="; Rscript -e "print(R.version.string); print(installed.packages()[, c('Package','Version')])"; \
      echo "=== FAST3 R ==="; micromamba run -p "$FAST3_ENV" Rscript -e "print(R.version.string); library(Fast3VmrMLM); print(packageVersion('Fast3VmrMLM'))"; \
    } > /opt/customgwas_versions.txt \
    && "$VENV_PATH/bin/python" -m pip freeze > /opt/requirements.lock.txt

COPY beagle.27Feb25.75f.jar /work/beagle.27Feb25.75f.jar
COPY docker/entrypoint.sh /usr/local/bin/customgwas-entrypoint.sh
RUN chmod +x /usr/local/bin/customgwas-entrypoint.sh

WORKDIR /work

EXPOSE 8888
ENTRYPOINT ["/usr/local/bin/customgwas-entrypoint.sh"]
