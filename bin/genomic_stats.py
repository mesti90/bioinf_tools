from basic_functions import *

class GenomicStatsAnalysis(BaseAnalysis):
	"""Class for calculating genomic statistics."""

	def __init__(self):
		super().__init__("genomic_stats")

	def add_custom_arguments(self, parser):
		"""Adds genomic stats-specific arguments."""
		parser.add_argument("-container", help="Singularity container for executing script", default="/node10_R10/vasarhelyib/docker/seqtk.1.4.sif")

	def run_analysis(self):
		"""Calculates GC content of a genome assembly and writes to output file."""
		genome = self.pargs.genome if self.pargs.genome else get_basename(self.pargs.assembly)
		gc_out_file = self.pargs.output

		comp = run_command(f"seqtk comp {self.pargs.assembly}", container=self.pargs.container).stdout.split("\n")
		total_length, total_gc, total_non_ambig = 0, 0, 0
		contig_num = len(comp)

		try:
			for row in comp:
				block = row.split()
				total_length += int(block[1])
				total_gc += int(block[3]) + int(block[4])
				total_non_ambig += total_gc + int(block[2]) + int(block[5])
			gc_content = total_gc / total_length if total_length else 0
		except:
			gc_content = "NA"

		with open(gc_out_file, "w") as g:
			wtr = csv.writer(g, delimiter="\t")
			wtr.writerow(["genome_size", "gc_content", "N_count", "contig_number"])
			wtr.writerow([total_length, gc_content, total_non_ambig, contig_num])

		msg(f"Genomic stats computed: {gc_out_file}")

def main(args=None):
	GenomicStatsAnalysis().main(args)

if __name__ == "__main__":
	main(args)
