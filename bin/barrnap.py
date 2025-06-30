from basic_functions import *

import os
import argparse
from pathlib import Path

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file", required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/16S/<genome>.16S_rRNA.fna")
	parser.add_argument("-tmp", help="Temporary dir, default: temp/16S/<genome>_16S")
	parser.add_argument("-container", help="Singularity container for executing script",default={"barrnap":"/node10_R10/vasarhelyib/docker/mesti90-barrnap.1.0.sif","seqtk":"/node10_R10/vasarhelyib/docker/staphb-seqtk.1.4.sif"})
	args = filter_args(parser, args)
	return parser.parse_args(args)

def run_analysis(assembly, tmp_out, container):
	run_command(f"barrnap --threads 40 --outseq {tmp_out} {assembly}", container=container)

def postprocess_rRNA(tmp_fna, output, container):
	filtered = tmp_fna.replace(".fna",".16S.fna")
	
	# Filter sequences starting with >16S_rRNA
	with open(tmp_fna) as infile, open(filtered, "w") as out:
		write = False
		for line in infile:
			if line.startswith(">"):
				write = line.startswith(">16S_rRNA")
			if write:
				out.write(line)
	
	# Deduplicate using seqtk
	run_command(f"seqkit rmdup --quiet -w 0 -s -o {output} {filtered}", container=container)

	msg(f"Ready with {output}")

def main(args=None):
	global pargs
	pargs = parse_args(args)
	##if not check_install(pargs.container_barrnap):
	##	return
	pargs.container = ast.literal_eval(pargs.container) if isinstance(pargs.container, str) else pargs.container
	
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else os.path.join("types", "16S", f"{genome}.16S_rRNA.fna")
	tmpdir = pargs.tmp if pargs.tmp else os.path.join("temp", "16S", f"{genome}_16S")
	tmp_out = os.path.join(tmpdir, f"{genome}.rRNA.fna")

	# Skip processing if output already exists
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {__name__}")
		return

	create_paths(tmpdir, Path(outfile).parent)

	if not os.path.isfile(tmp_out):
		run_analysis(pargs.assembly, tmp_out, pargs.container.get("barrnap"))

	postprocess_rRNA(tmp_out, outfile, pargs.container.get("seqkit"))

if __name__ == "__main__":
	main()
