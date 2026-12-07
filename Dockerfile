FROM python:3.12-slim-trixie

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
    LIBCIFPP_SHARE=/usr/share/libcifpp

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
 && python -c "import freesasa, gemmi, duckdb"

COPY README.md ./
COPY reboxitory ./reboxitory
COPY tests ./tests
RUN pip install --no-cache-dir --no-deps .

EXPOSE 8100
HEALTHCHECK --interval=30s --timeout=5s --start-period=20s \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://localhost:8100/health', timeout=4)"
CMD ["reboxitory", "serve", "--port", "8100"]
