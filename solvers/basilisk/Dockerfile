FROM docker.io/library/debian:bookworm-slim

ARG BASILISK_SHA256
RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential ca-certificates curl gawk \
    && rm -rf /var/lib/apt/lists/* \
    && curl -fsSL --retry 3 --max-time 120 \
      https://basilisk.fr/basilisk/basilisk.tar.gz -o /tmp/basilisk.tar.gz \
    && if [ -n "$BASILISK_SHA256" ]; then \
         echo "$BASILISK_SHA256  /tmp/basilisk.tar.gz" | sha256sum -c -; fi \
    && mkdir -p /opt \
    && sha256sum /tmp/basilisk.tar.gz > /opt/basilisk.sha256 \
    && tar xzf /tmp/basilisk.tar.gz -C /opt \
    && rm /tmp/basilisk.tar.gz \
    && cd /opt/basilisk/src && ln -s config.gcc config \
    && make -C ast && make qcc

ENV BASILISK=/opt/basilisk/src
ENV PATH=/opt/basilisk/src:$PATH
WORKDIR /work
