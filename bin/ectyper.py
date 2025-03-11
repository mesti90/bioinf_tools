from basic_functions import *

import os
import shutil
import argparse
from pathlib import Path

module_name = "mlst"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/ectyper/<genome>.ectyper.tsv")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-tmp",help="Temporary dir, default=temp/ectyper/<genome>_ectyper")
	parser.add_argument("-container", help="Singularity container for executing script")
	args = filter_args(parser, args)
	return parser.parse_args(args)


def run_analysis(assembly, tmpdir, threads, container):
	run_command(f"ectyper -i {assembly} -o {tmpdir}  -c {threads} --verify --pathotype", container = container)

def parse_raw(raw_result, output):
	columns_map = {
		"Species": "ECTyper|Species",
		"O-type": "ECTyper|O-type",
		"H-type": "ECTyper|H-type",
		"Pathotype": "ECTyper|Pathotype",
		"StxSubtypes": "ECTyper|StxSubtypes"
	}
	
	# Read the TSV file
	try:
		df = pd.read_csv(raw_result, sep='\t')
	except Exception as e:
		print(f"Error reading {raw_result}: {e}")
		return
	
	for col in columns_map.keys():
		if col not in df.columns:
			df[col] = "NA"  # Assign NA if the column is missing
			
	# Replace "ND" values with "NA"
	df.replace("ND", "NA", inplace=True)
	
	# Rename the columns
	df = df[list(columns_map.keys())].rename(columns=columns_map)
	
	# Write to output file
	df.to_csv(output, sep='\t', index=False)
	
	msg(f"Ready with {output}")

def read_output(outfile):
	return read_oneliner_table(outfile)

def check_install(container):
	return check_install_general("ectyper", "-h", container=container)

def main(args=None):
	global pargs
	pargs = parse_args(args)
	##if not check_install(pargs.container):
	##	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else os.path.join("types","ectyper",f"{genome}.ectyper.tsv")
	tmpdir = pargs.tmp if pargs.tmp else os.path.join("temp","ectyper",f"{genome}_ectyper")
	tmp_out = os.path.join(tmpdir, "output.tsv")

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return
	
	create_paths(tmpdir, Path(outfile).parent)
	
	if not os.path.isfile(tmp_out):
		run_analysis(pargs.assembly,  tmpdir, pargs.threads, pargs.container)
	
	parse_raw(tmp_out, outfile)

if __name__ == "__main__":
	main()
