from basic_functions import *

import os
import shutil
import argparse
from pathlib import Path

module_name = "kraken"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file",default="types/kraken/<GENOME>.kraken.tsv")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/kraken")
	parser.add_argument("-db_path", help="Kraken database path", default="/node8_R10/kintses_lab/databases/kraken2/")
	parser.add_argument("-db_name", help="Kraken database name", default="bacteria_v230502")	
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/kraken_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def run_analysis(assembly,raw,report,db_path,db_name,threads, container):
	"""Run kraken2 classification"""
	db = os.path.join(db_path, db_name)
	run_command(f"kraken2 --db {db} --threads {threads} --output {raw} --report {report} {assembly}", container=container)

def install_database(db_path, db_name, container):
	db_dir = os.path.join(db_path, db_name)
	if os.path.isdir(db_dir):
		msg(f"Kraken2 db already installed here: {db_dir}",onscreen=True)
		return
	if not os.path.isdir(os.path.join(db_dir, "library")):
		run_command(f"kraken2-build --download-library 'bacteria' --db {db_name}", container)
	if not os.path.isdir(os.path.join(db_dir, "taxonomy")):
		run_command(f"kraken2-build --download-taxonomy --db {db_name}", container)
	run_command(f"kraken2-build --build --threads 30 --db {db_name}", container)
	

def process_kraken_report(genome, kraken_report, kraken_out):
	"""Process Kraken2 report extracting the most frequent taxon."""
	msg(f"Processing {kraken_report}")
	fieldnames = ["assembly", "kraken2_taxid", "kraken2_taxon_name", "kraken2_taxid_freq"]
	outrow = {x:"NA" for x in fieldnames}
	outrow["assembly"] = genome
	frequency = 0
	with open(kraken_report) as f, open(kraken_out,"w") as g:
		wtr = csv.DictWriter(g,delimiter="\t", fieldnames=fieldnames)
		wtr.writeheader()
		
		#Iterate through the report lines
		for line in f:
			block = line.strip().split("\t")
			if block[3] == "S":
				_freq = smartfloat(block[0].strip())
				# Update outrow if frequency is greater
				if _freq > frequency:
					outrow.update({"kraken2_taxid": block[4].strip(),
						 "kraken2_taxon_name": block[5].strip(),
						 "kraken2_taxid_freq": block[0].strip()
						})
					frequency = _freq
				elif _freq == frequency:
					for ix, key in enumerate(fieldnames[1:], start = 4):
						outrow[key] = f"{outrow[key]}|{block[ix].strip()}"
		wtr.writerow(outrow)
	msg(f"Ready with {kraken_out}")

def read_output(outfile):
	return read_oneliner_table(outfile)

def check_install(container):
	return check_install_general("kraken2","--version", container=container)


def main(args=None):
	pargs = parse_args(args)
	#if not check_install(container):
	#	return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	
	# Ensure required directories exist

	# File paths
	kraken_base = os.path.join(pargs.tmp, genome)
	kraken_raw = f"{kraken_base}.kraken.raw.tsv"
	kraken_report = f"{kraken_base}.kraken.report.tsv"
	outfile = pargs.output if pargs.output else f"results/kraken/{genome}.kraken.tsv"
		
	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping kraken")
		return
	
	create_paths(pargs.tmp, Path(outfile).parent)
	# Run kraken2 if the report file doesn't exist
	if not os.path.isfile(kraken_report):
		run_analysis(pargs.assembly, kraken_raw, kraken_report, pargs.db_path, pargs.db_name, pargs.threads, pargs.container)

	# Process kraken2 report
	process_kraken_report(genome, kraken_report, outfile)



if __name__ == "__main__":
	main()
