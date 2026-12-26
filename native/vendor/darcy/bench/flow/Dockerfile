FROM python:3.12-slim-trixie
RUN apt-get update && apt-get install -y --no-install-recommends libopm-simulators-bin rustc time \
    && rm -rf /var/lib/apt/lists/*
ENV OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
