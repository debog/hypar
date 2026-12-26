#!/usr/bin/env bash

set -eu -o pipefail

sudo apt-get -qqq update

sudo apt-get install -y --no-install-recommends\
    build-essential \
    ca-certificates \
    cmake

sudo apt-get install -y --no-install-recommends\
    mpich libmpich-dev \
    gnupg \
    pkg-config \
    wget

wget -q https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2404/x86_64/cuda-keyring_1.1-1_all.deb
sudo dpkg -i cuda-keyring_1.1-1_all.deb
sudo apt-get update
sudo apt-get install -y \
    cuda-command-line-tools-12-9 \
    cuda-compiler-12-9           \
    cuda-cupti-dev-12-9          \
    cuda-minimal-build-12-9      \
    cuda-nvml-dev-12-9           \
    cuda-nvtx-12-9               \
    libcurand-dev-12-9
sudo ln -s cuda-12.9 /usr/local/cuda
