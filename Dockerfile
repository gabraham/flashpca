# Builds flashpca from this copy of the source code, and runs its tests.
#
#    docker build -t flashpca .
#
# See docker.md.
FROM ubuntu:24.04

RUN apt-get update && \
   DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      build-essential ca-certificates wget python3 \
      libeigen3-dev libboost-dev libboost-program-options-dev && \
   apt-get clean

RUN useradd -m flashpca-user
USER flashpca-user
WORKDIR /home/flashpca-user

# Spectra is a header-only library
RUN wget -q https://github.com/yixuan/spectra/archive/refs/tags/v1.2.0.tar.gz \
      -O spectra.tar.gz && \
   tar xzf spectra.tar.gz

COPY --chown=flashpca-user . flashpca

RUN cd flashpca && \
   make all test \
      EIGEN_INC=/usr/include/eigen3 \
      BOOST_INC=/usr/include \
      BOOST_LIB=/usr/lib/$(uname -m)-linux-gnu \
      SPECTRA_INC=$HOME/spectra-1.2.0/include

ENV PATH="/home/flashpca-user/flashpca:${PATH}"
