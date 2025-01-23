from basic_functions import *

def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-a", help="Assembly file. Might be fasta or gzipped fasta",required=True)
	parser.add_argument("-g", help="Genome name. Default: basename of the assembly file")
	parser.add_argument("-o", help="Output file, default: types/busco/<genome>.tsv")
	parser.add_argument("-tmp",help="Temporary dir", default="temp/busco")
	parser.add_argument("-d", help="Busco download path",default = "busco_downloads")
	parser.add_argument("-l", help="Busco lineage name", required=True)
	parser.add_argument("-n", help="Number of threads", type=int, default=1)
	return parser.parse_args(args)


def check_install():
	try:
		result = subprocess.run(["busco", "-v"], capture_output=True, text=True, check=True)
		return True
	except FileNotFoundError:
		print("Busco is not installed. Please install this software.")
		return False
	except subprocess.CalledProcessError as e:
		print(f"Error checking Busco installation: {e}")
		return False


def run_analysis(genome, assembly, busco_final_out):
	busco_result = f"busco_{genome}"
	busco_resdir = os.path.join(pargs.tmp,busco_result)
	busco_out_file = os.path.join(busco_resdir,f"short_summary.specific.{pargs.l}.{busco_result}.txt")
	if not os.path.isfile(busco_out_file) and not os.path.isfile(busco_final_out):
		cmd = f"busco -f -q -i {assembly} -l {pargs.l} -m genome -o {busco_result} --download_path {pargs.d} --out_path {pargs.tmp} --offline > /dev/null 2> /dev/null"
		sysexec(cmd)
		if os.path.isfile(busco_out_file):
			shutil.move(busco_out_file,busco_final_out)
	safe_remove(busco_resdir)

def download_lineage(lineage, path):
	sysexec(f"busco --download {l} --download_path {d}")



def main(args=None):
	if not check_install():
		return
	pargs = parse_args(args)
	genome = pargs.g if pargs.g else get_basename(pargs.a)
	outfile = pargs.o if pargs.o else f"types/busco/{genome}.busco.tsv"
	
	# Ensure required directories exist
	for path in [pargs.tmp, Path(outfile).parent, pargs.d]:
		mkdir_force(path)

	# Skip processing if output already exists"""
	if os.path.isfile(outfile):
		msg(f"{outfile} exists, skipping busco")
		return
	
	run_analysis(genome, pargs.a, outfile)

if __name__ == "__main__":
	main()
