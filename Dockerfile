FROM debian:trixie-slim AS build

RUN apt-get update \
    && apt-get upgrade -y \
    && apt-get install -y --no-install-recommends build-essential zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY src/ .
# Statically linked so the runtime image needs no OS packages at all: the tool
# uses only zlib, libm and pthreads, and never touches NSS or dlopen.
RUN make ZLIBNG=0 ACCELERATE=0 LDFLAGS=-static \
    && make ZLIBNG=0 ACCELERATE=0 LDFLAGS=-static test

FROM scratch

COPY --from=build /src/svht_denoise /usr/local/bin/svht_denoise

ENTRYPOINT ["/usr/local/bin/svht_denoise"]
