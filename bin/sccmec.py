from basic_functions import *
import os
import argparse
import pandas as pd
from pathlib import Path

module_name = "sccmec"

def parse_args(args=None):
	"""Parse command-line arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file (FASTA format)", required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/sccmec/<genome>.sccmec.tsv")
	parser.add_argument("-tmp", help="Temporary directory, default: temp/sccmec/<genome>_sccmec")
	parser.add_argument("-container", help="Singularity container for executing script")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def run_analysis(assembly, tmpdir, container):
	"""Run the SCCmec command"""
	genome = os.path.basename(assembly).replace(".fna", "")
	prefix = f"{genome}_sccmec_type"
	cmd = (
		f"sccmec -i {assembly} "
		f"--yaml-targets /opt/sccmec/data/sccmec-targets.yaml "
		f"--yaml-regions /opt/sccmec/data/sccmec-regions.yaml "
		f"--targets /opt/sccmec/data/sccmec-targets.fasta "
		f"--regions /opt/sccmec/data/sccmec-regions.fasta "
		f"--outdir {tmpdir} "
		f"--prefix {prefix} "
		f"--min-targets-pident 90 --min-targets-coverage 80 "
		f"--min-regions-pident 85 --min-regions-coverage 83"
	)
	
	run_command(cmd, container = container)

def parse_raw_sccmec(raw_file, outfile):
	"""Extract 'type', 'subtype', and 'mecA' columns and save to final output"""
	if not os.path.isfile(raw_file):
		msg(f"Raw SCCmec result file {raw_file} not found.")
		return
	
	df = pd.read_csv(raw_file, sep='\t', usecols=["type","subtype","mecA"])
	df = df.rename(columns={"type": "sccmec|type", "subtype": "sccmec|subtype", "mecA": "sccmec|mecA"})
	
	# Replace 'multiple' with 'NA'
	df.replace("multiple", "NA", inplace=True)
	df.replace("-", "NA", inplace=True)
	
	# Save final processed output
	df.to_csv(outfile, sep='\t', index=False)

def read_output(outfile):
	return read_oneliner_table(outfile)

def main(args=None):
	"""Main execution function"""
	pargs = parse_args(args)
	
	genome = pargs.genome if pargs.genome else get_basename(pargs.i)
	outfile = pargs.output if pargs.output else os.path.join("types", "sccmec", f"{genome}.sccmec.tsv")
	tmpdir = pargs.tmp if pargs.tmp else os.path.join("temp", "sccmec", f"{genome}_sccmec")
	
	raw_result = os.path.join(tmpdir, f"{genome}_sccmec_type.tsv")

	# Skip processing if output already exists
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return

	create_paths(tmpdir, Path(outfile).parent)

	if not os.path.isfile(raw_result):
		run_analysis(pargs.assembly, tmpdir, pargs.container)

	parse_raw_sccmec(raw_result, outfile)

if __name__ == "__main__":
	main()
