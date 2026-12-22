# Nextflow with nf-test, for dev/nf. The Docker client of the Nextflow image is too old for current daemons.
FROM python:3.13-slim-bookworm AS nftest
ARG NFTEST_VERSION=0.9.5
RUN python -c "import urllib.request as u; u.urlretrieve('https://github.com/askimed/nf-test/releases/download/v${NFTEST_VERSION}/nf-test-${NFTEST_VERSION}.tar.gz', '/tmp/n.tgz')" \
 && mkdir /nft && tar -xzf /tmp/n.tgz -C /nft && ls -l /nft

FROM docker:29.9.3-cli AS docker-cli

FROM nextflow/nextflow:26.10.6
COPY --from=nftest /nft/ /usr/local/bin/
COPY --from=docker-cli /usr/local/bin/docker /usr/local/bin/docker
RUN nf-test version && docker --version
ENTRYPOINT []
