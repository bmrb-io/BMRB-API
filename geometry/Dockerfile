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

FROM python:3.12-slim-trixie

# mkdssp (DSSP 4.4) and the mmCIF dictionaries it reads. The Chemical Component Dictionary it also
#  needs comes from the mounted wwPDB archive at ingest time.
RUN apt-get update \
 && apt-get install -y --no-install-recommends dssp libcifpp-data \
 && rm -rf /var/lib/apt/lists/* \
 && mkdssp --version

# Java, for PANAV (stages/referencing.py; the jar is in reboxitory/data)
RUN apt-get update \
 && apt-get install -y --no-install-recommends default-jre-headless \
 && rm -rf /var/lib/apt/lists/* \
 && java -version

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
#  is compiled from source, so a C compiler is installed for this step and removed again.
COPY pyproject.toml ./
RUN apt-get update \
 && apt-get install -y --no-install-recommends gcc libc6-dev \
 && python -c "import tomllib; p = tomllib.load(open('pyproject.toml', 'rb'))['project']; \
print('\n'.join(p['dependencies'] + p['optional-dependencies']['test']))" > /tmp/requirements.txt \
 && pip install --no-cache-dir -r /tmp/requirements.txt \
 && apt-get purge -y --auto-remove gcc libc6-dev \
 && rm -rf /var/lib/apt/lists/* /tmp/requirements.txt \
 && python -c "import freesasa, gemmi, duckdb, pynmrstar, psycopg"

COPY README.md ./
COPY reboxitory ./reboxitory
COPY tests ./tests
RUN pip install --no-cache-dir --no-deps .

EXPOSE 8100
HEALTHCHECK --interval=30s --timeout=5s --start-period=20s \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://localhost:8100/health', timeout=4)"
CMD ["reboxitory", "serve", "--port", "8100"]
