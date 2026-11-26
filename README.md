# bioinf_tools

Add git as submodule:

    git@github.com:mesti90/bioinf_tools.git

Import everything to your python script:

    import sys
    sys.path.insert(0, "bioinf_tools/bin/")
    from basic_functions import *

Before running bioinf_tools, you should either manually install all packages, or call: _(currently untested)_

    python3 -m venv .bioinf_venv
    source .bioinf_venv/bin/activate
    pip install -r python3_requirements.txt



How to run?

    python3 bioinf_tools/bin/genome_typing_merged.py -h
    usage: genome_typing_merged.py [-h] [-s SAMPLES] --species {ecoli,stapha,cuti,klebsi} [-exclude_samples EXCLUDE_SAMPLES] [-p PREFIX] [-f] [-debug] [-n THREADS] [-threads_per_sample THREADS_PER_SAMPLE] [-t TOOLS] [--typing] [--collect] [--tree]
    
    Run genomic typing and analysis pipeline.
    
    optional arguments:
      -h, --help            show this help message and exit
    
    General settings:
      -s SAMPLES, --samples SAMPLES
                            List of samples (TSV file). (default: samples.tsv)
      --species {ecoli,stapha,cuti,klebsi}
                            Specify the species: ecoli, stapha, cuti or klebsi. (default: None)
      -exclude_samples EXCLUDE_SAMPLES
                            List of samples to exclude. (default: None)
      -p PREFIX, --prefix PREFIX
                            Prefix for output files. (default: samples)
      -f, --force           Force overwriting typing table. (default: False)
      -debug                Enable debug mode. (default: False)
    
    Parallelization settings:
      -n THREADS, --threads THREADS
                            Number of threads (max 8 for Kraken to avoid memory overhead). (default: 8)
      -threads_per_sample THREADS_PER_SAMPLE
                            Threads allowed per sample (threads_per_sample * threads ≤ 48). (default: 4)
    
    Tool selection:
      -t TOOLS, --tools TOOLS
                            Comma-separated list of tools to use. (default: None)
    
    Pipeline modules:
      --typing              Run typing module only. (default: False)
      --collect             Run result collection only. (default: False)
      --tree                Run tree construction only. (default: False)


Suggested commands:

    python3 bioinf_tools/bin/genome_typing_merged.py -s samples.tsv --species cuti --typing

and
    
    python3 bioinf_tools/bin/genome_typing_merged.py -s samples.tsv --species cuti --collect

Should also work:

    python3 bioinf_tools/bin/genome_typing_merged.py -s samples.tsv --species cuti --typing --collect
    
