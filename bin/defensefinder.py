from basic_functions import *
import os
import shutil
import argparse
from pathlib import Path
import ipdb

module_name = "defensefinder"

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file. Default=result/defensefinder/<genome>.tsv")
	parser.add_argument("-tmp",help="Temporary dir. Default: temp/defensefinder/genome_<defensefinder>")
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-db_path", help="Path for defensefinder models")
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/defensefinder_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)



def run_analysis(assembly, outfolder, threads, container, db_path):
	"""Runs DefenseFinder on the given assembly file."""
	#ipdb.set_trace()
	result = run_command(f"defense-finder run -o {outfolder} -w {threads} {assembly} --models-dir={db_path}", container=container)
	
	#if result.stderr or "Error" in result.stdout:
	#	msg(f"DefenseFinder failed: {result.stderr or result.stdout}", log_level=logging.ERROR)
	#	raise RuntimeError("DefenseFinder execution failed.")
	


def process_defensefinder_raw(raw, outfile):
	if not os.path.isfile(raw):
		msg(f"Error: DefenseFinder result file {raw} not found.", log_level=logging.ERROR)
		return
	
	types, subtypes = set(), set()
	#Read defense finder result to extract types and subtypes
	try:
		with open(raw) as f:
			rdr = csv.reader(f,delimiter="\t")
			next(rdr, None) #Skip the header
			for row in rdr:
				types.add(row[1])
				subtypes.add(f"{row[1]}__{row[2]}")
		
		with open(outfile,"w", newline="") as g:
			wtr = csv.writer(g,delimiter="\t")
			wtr.writerow([f"Defensefinder|{x}" for x in ["Number_of_types","Types","Number_of_subtypes","Subtypes"]])
			all_types = "|".join(sorted(types)) if types else "-"
			all_subtypes = "|".join(sorted(subtypes))  if subtypes else "-"
			wtr.writerow([len(types), all_types, len(subtypes), all_subtypes])
		
		msg(f"DefenseFinder processing complete: {outfile}", log_level=logging.INFO)
	
	except Exception as e:
		msg(f"Error processing DefenseFinder file {raw_file}: {e}", log_level=logging.ERROR)

def read_output(outfile):
	"""Reads DefenseFinder output and returns the extracted data."""
	return read_oneliner_table(outfile)

def install_database(db_path, db_name=None, container=None):
	if os.path.isdir(db_path):
		msg(f"DefenseFinder database is already installed here: {db_path}")
		return
	run_command(f"defense-finder update --models-dir {db_path}", container=container)

def check_install(container):
	"""Checks if DefenseFinder is installed inside the container."""
	return check_install_general("defense-finder", "version", container=container)

def main(args=None):
	"""Main function to execute DefenseFinder analysis."""
	pargs = parse_args(args)
	#if not check_install():
	#	msg("Error: DefenseFinder is not installed or not working.", log_level=logging.ERROR)
	#	return
	assembly_base = get_basename(pargs.assembly)
	assembly_without_gz = remove_gz(os.path.basename(pargs.assembly))
	genome = pargs.genome if pargs.genome else assembly_base
	outfile = pargs.output if pargs.output else os.path.join("results","defensefinder", f"{genome}.defensefinder.tsv")
	tempdir = pargs.tmp if pargs.tmp else os.path.join("temp","defensefinder",f"{genome}_defensefinder")
	df_raw = os.path.join(tempdir,f"{assembly_without_gz}_defense_finder_systems.tsv")
	
	
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping {module_name}")
		return
	
	# Ensure required directories exist
	create_paths(tempdir, Path(outfile).parent)
	
	if not os.path.isfile(df_raw):
		run_analysis(pargs.assembly, tempdir, pargs.threads, pargs.container, pargs.db_path)

	process_defensefinder_raw(df_raw, outfile)



if __name__ == "__main__":
	main()
