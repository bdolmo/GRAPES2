#!/usr/bin/env python3

import os
import sys
import subprocess
# import argparse
import yaml
import wget

curr_dir = os.getcwd()


def download_annotations():
    """
    Download annotation files

    :returns: None.
    :rtype: None
    """
    ann_dir = curr_dir + "/annotations/mappability"
    if not os.path.isdir(ann_dir):
        os.mkdir(ann_dir)

    mappability_hg19_name = "wgEncodeCrgMapabilityAlign100mer.chr.bedgraph.gz"
    mappability_hg19_file = ann_dir + "/" + mappability_hg19_name
    cmd = "wget https://www.dropbox.com/s/hjf0a9ga8je6ndz/wgEncodeCrgMapabilityAlign100mer.chr.bedgraph.gz?dl=0 -O {}".format(mappability_hg19_file)
    p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
    stderr=subprocess.PIPE)

    mappability_hg38_name = "GRCh38.mappability.100mer.bedGraph.gz"
    mappability_hg38_file = ann_dir + "/" + mappability_hg38_name
    cmd = "wget https://www.dropbox.com/s/3hnvpczq9sbown6/GRCh38.mappability.100mer.bedGraph.gz?dl=0 -O {}".format(mappability_hg38_file)
    p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
    stderr=subprocess.PIPE)

# GIAB v3.3 "all difficult regions": tandem repeats, low mappability, segmental
# duplications, extreme GC and other regions where calls are less reliable.
# Breakpoint calls with a cut inside them get the MASKED flag.
GIAB_URL = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.3"
MASK_FILES = {
    "hg19": GIAB_URL + "/GRCh37@all/Union/GRCh37_alldifficultregions.bed.gz",
    "hg38": GIAB_URL + "/GRCh38@all/Union/GRCh38_alldifficultregions.bed.gz",
}


def download_mask():
    """
    Download the GIAB difficult regions for both genome versions. GRCh37 names
    chromosomes 1, 2...; hg19 names them chr1, chr2..., so they are renamed.

    :returns: None.
    :rtype: None
    """
    import gzip
    import urllib.request

    mask_dir = os.path.join(curr_dir, "annotations", "mask")
    os.makedirs(mask_dir, exist_ok=True)
    for genome, url in MASK_FILES.items():
        path = os.path.join(mask_dir, f"GIAB_v3.3_alldifficultregions.{genome}.bed.gz")
        if os.path.isfile(path):
            continue
        print(f" INFO: Downloading the {genome} mask from {url}")
        downloaded = path + ".download"
        urllib.request.urlretrieve(url, downloaded)
        with gzip.open(downloaded, "rt") as source, gzip.open(path + ".tmp", "wt") as target:
            for line in source:
                if line.startswith("#"):
                    continue
                if not line.startswith("chr"):
                    line = "chr" + line
                target.write(line)
        os.replace(path + ".tmp", path)
        os.remove(downloaded)


def execute_setup():
    """
    Execute setup.py install via pip

    :returns: None.
    :rtype: None
    """

    msg = " INFO: Installing python packages via pip"
    print(msg)

    cmd = "pip3 install ."
    p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
    stderr=subprocess.PIPE)

def build_cpp():
    """
    Build the native tools through setup.py using the current Python interpreter.

    :returns: None.
    :rtype: None
    """
    cpp_dirs = {
        'htslib' : curr_dir + '/bin/htslib',
        'seqlib' : curr_dir + '/bin/SeqLib',
        'targetdepth': curr_dir + '/bin/TargetDepth'
    }

    for project in cpp_dirs:
      os.chdir(cpp_dirs[project])

      if project is 'seqlib':
        cmd = "make clean"
        p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
        stderr=subprocess.PIPE)

        cmd = "./configure"
        p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
        stderr=subprocess.PIPE)

        cmd ="make CXXFLAGS=\"-std=c++11\""
        p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
        stderr=subprocess.PIPE)

        cmd = "make install"
        p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
        stderr=subprocess.PIPE)
      else:
        cmd = "make clean"
        p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
        stderr=subprocess.PIPE)

        cmd = "make install"
        p1 = subprocess.run(cmd, shell=True, stdout=sys.stdout,
        stderr=subprocess.PIPE)


if __name__ == "__main__":
    download_annotations()
    download_mask()
    sys.exit()
    build_cpp()
    sys.exit()
    execute_setup()
