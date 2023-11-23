# Lung microbiome visium

Tool to design probes under various constraints (for use with [Visium Spatial Gene Expression](https://www.10xgenomics.com/products/spatial-gene-expression)).

## Installation

This software currently requires the installation of the following dependencies. It is recommended to follow repository instructions to install these packages from source:
- [kmer-counter](https://github.com/alexpreynolds/kmer-counter)
- [jellyfish](https://github.com/gmarcais/Jellyfish#from-source)

Once the binaries have been built, put them somewhere on your `PATH`.

Next, create a virtual environment to install the necessary python package dependencies:
```
python -m venv venv
source venv/bin/activate
pip install --upgrade setuptools wheel pip
pip install -r requirements.txt
```

## Usage

TBC