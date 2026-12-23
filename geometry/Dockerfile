# Reduce (hydrogens; https://github.com/rlabduke/reduce), built from a pinned commit (version 4.17).
#  Installed under /opt/reduce: bin/reduce and its het dictionary, which it finds by itself.
FROM python:3.12-slim-trixie AS reduce
ARG REDUCE_COMMIT=6749e64de95fd37bc552014c03a0ababba8a8ef3
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl cmake make g++ \
 && rm -rf /var/lib/apt/lists/*
RUN mkdir -p /src /build \
 && curl -fsSL https://github.com/rlabduke/reduce/archive/${REDUCE_COMMIT}.tar.gz | tar -xz -C /src --strip-components=1 \
 && cmake -S /src -B /build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/reduce \
          -DHET_DICTIONARY=/opt/reduce/reduce_wwPDB_het_dict.txt -DHET_DICTOLD=/opt/reduce/reduce_het_dict.txt \
 && cmake --build /build -j"$(nproc)" \
 && cmake --install /build \
 && /opt/reduce/bin/reduce -Version 2>&1 | head -1

FROM python:3.12-slim-trixie AS service

# mkdssp (DSSP 4.4) and the mmCIF dictionaries it reads. The Chemical Component Dictionary it also
#  needs comes from the mounted wwPDB archive at ingest time.
RUN apt-get update \
 && apt-get install -y --no-install-recommends dssp libcifpp-data \
 && rm -rf /var/lib/apt/lists/* \
 && mkdssp --version

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    HOME=/tmp \
    REBOXITORY_DATA=/data \
    PDB_ARCHIVE=/archive \
    REBOXITORY_MKDSSP=mkdssp \
    REBOXITORY_REDUCE=/opt/reduce/bin/reduce \
    LIBCIFPP_SHARE=/usr/share/libcifpp

COPY --from=reduce /opt/reduce /opt/reduce
RUN /opt/reduce/bin/reduce -Version 2>&1 | head -1

WORKDIR /opt/reboxitory

# Dependencies first, so that code changes don't reinstall them. freesasa has no Linux wheels and
#  is compiled from source, and panav_rs (PANAV) is Rust, so a C compiler and cargo are installed
#  for this step and removed again.
COPY pyproject.toml ./
RUN apt-get update \
 && apt-get install -y --no-install-recommends gcc libc6-dev cargo \
 && python -c "import tomllib; p = tomllib.load(open('pyproject.toml', 'rb'))['project']; \
print('\n'.join(p['dependencies'] + p['optional-dependencies']['test']))" > /tmp/requirements.txt \
 && pip install --no-cache-dir -r /tmp/requirements.txt \
 && apt-get purge -y --auto-remove gcc libc6-dev cargo \
 && rm -rf /var/lib/apt/lists/* /tmp/requirements.txt \
 && python -c "import freesasa, gemmi, duckdb, pynmrstar, psycopg, panav_rs"

COPY README.md ./
COPY reboxitory ./reboxitory
COPY tests ./tests
RUN pip install --no-cache-dir --no-deps .

EXPOSE 8100
HEALTHCHECK --interval=30s --timeout=5s --start-period=20s \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://localhost:8100/health', timeout=4)"
CMD ["reboxitory", "serve", "--port", "8100"]

# With the parser of original restraint files, for "reboxitory convert-mr" (MR_CONVERSION.md): about 300 MB
#  that only that job needs, so an image of its own (docker build --target mr-converter)
FROM service AS mr-converter
COPY requirements-mr.txt ./
RUN python -m venv /opt/mr \
 && /opt/mr/bin/pip install --no-cache-dir -r requirements-mr.txt \
 && /opt/mr/bin/python -I "$(python -c 'from reboxitory.mr_convert import WORKER; print(WORKER)')" --version
ENV REBOXITORY_MR_PYTHON=/opt/mr/bin/python
HEALTHCHECK NONE
CMD ["reboxitory", "convert-mr"]

# The image built when no target is named
FROM service
