from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-assembly", help="Assembly file. Only fasta supported",required=True)
	parser.add_argument("-genome", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-output", help="Output file, default: types/busco/<genome>.tsv")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/busco")
	parser.add_argument("-db_path", help="Busco download path",default = "busco_downloads")
	parser.add_argument("-db_name", help="Busco lineage name", required=True)
	parser.add_argument("-threads", help="Number of threads", type=int, default=1)
	parser.add_argument("-container", help="Singularity container for executing script",default="/node10_R10/vasarhelyib/docker/busco_1.0.sif")
	args = filter_args(parser, args)
	return parser.parse_args(args)

def download_lineage(lineage, path, container):
	if not os.path.isdir(f"{path}/lineages/{lineage}"):
		run_command(f"busco --download {lineage} --download_path {path}", container=container)


def run_analysis(genome, assembly, busco_final_out, container, db_path, db_name, tmpdir):
	busco_result = f"busco_{genome}"
	busco_resdir = os.path.join(pargs.tmp,busco_result)
	busco_out_file = os.path.join(busco_resdir,f"short_summary.specific.{pargs.l}.{busco_result}.txt")
	if not os.path.isfile(busco_out_file) and not os.path.isfile(busco_final_out):
		run_command(f"busco -f -q -i {assembly} -l {db_name} -m genome -o {busco_result} --download_path {db_path} --out_path {tmpdir} --offline > /dev/null 2> /dev/null", container=container)
		if os.path.isfile(busco_out_file):
			shutil.move(busco_out_file,busco_final_out)
	safe_remove(busco_resdir)

def parse_busco(busco_raw, outfile): #TODO
	res = None
	with open(busco_raw) as f:
		for line in f:
			line = line.strip()
			if not len(line) or line[0] == "#":
				continue
			if line[0] == "C":
				res = line.split("[")[0].split(":")[1].strip("%")
				break
	with open(outfile, "w") as g:
		g.write(res)

def read_output(outfile):
	return {"busco": get_file_content(outfile)}

def check_install():
	return check_install_general("busco", "-v", container=pargs.container)

def main(args=None):
	global pargs
	pargs = parse_args(args)
	if not check_install():
		return
	genome = pargs.genome if pargs.genome else get_basename(pargs.assembly)
	outfile = pargs.output if pargs.output else f"types/busco/{genome}.busco.tsv"

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping busco")
		return
	
	create_paths(pargs.tmp, Path(outfile).parent, pargs.db_path)
	
	run_analysis(genome, pargs.assembly, outfile,pargs.container, pargs.db_path, pargs.db_name, pargs.tmp)

if __name__ == "__main__":
	main()
