FROM ubuntu:24.04
ARG DEBIAN_FRONTEND=noninteractive

# this is home for root user
WORKDIR /root

# import plumed code.
# assumes a file plumed2.tgz is present in the Dockerfile directory
COPY plumed2.tgz /root/

# install libraries and plumed
RUN apt-get -yq update \
 && apt-get -yq install --no-install-recommends \
    g++ gawk git libfftw3-dev libgomp1 libopenblas-dev libopenmpi-dev \
    make openmpi-bin openssh-client python3 vim xxd zlib1g-dev \
 && tar xzf plumed2.tgz \
 && cd plumed2 \
 && ./configure --enable-modules=all CXXFLAGS=-O3 \
 && make -j 4 \
 && make install \
 && cd ../ \
 && rm -fr plumed2 \
 && rm -f plumed2.tgz \
 && rm -rf /var/lib/apt/lists/*

# switch to plumed user
RUN useradd -ms /bin/bash plumed
USER plumed
WORKDIR /home/plumed

# by default enter bash
CMD /bin/bash

