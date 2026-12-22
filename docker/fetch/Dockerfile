# Downloads and light text processing: curl, aria2, poppler, Python standard library
FROM python:3.13-slim-bookworm
RUN apt-get update \
    && apt-get install -y --no-install-recommends aria2 ca-certificates curl poppler-utils unzip \
    && rm -rf /var/lib/apt/lists/*
