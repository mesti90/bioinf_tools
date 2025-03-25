from basic_functions import *

class GenomicStatsAnalysis(BaseAnalysis):
	"""Class for calculating genomic statistics."""

	def __init__(self):
		super().__init__("genomic_stats")

	def add_custom_arguments(self, parser):
		"""Adds genomic stats-specific arguments."""
		parser.add_argument("-container", help="Singularity container for executing script", default="/node10_R10/vasarhelyib/docker/seqtk.1.4.sif")
	
	def get_N(self, lengths, N):
		'''Calculates the length of the shortest contig for which longer or equal-length contigs cover at least N% of the assembly.'''
		# Extract lengths of contigs and sort them in descending order
		lengths = sorted(lengths, reverse=True)
		total_length = sum(lengths)
		sub_length = 0
		if len(lengths):
			res = 0
			for item in lengths:
				sub_length += item
				if sub_length / total_length >= N / 100:
					res = item
					break
			return res
		else:
			return 0
	
	def run_analysis(self):
		"""Calculates GC content of a genome assembly and writes to output file."""
		genome = self.pargs.genome if self.pargs.genome else get_basename(self.pargs.assembly)
		gc_out_file = self.pargs.output

		comp = run_command(f"seqtk comp {self.pargs.assembly}", container=self.pargs.container).stdout.split("\n")
		total_length, total_gc, total_non_ambig = 0, 0, 0
		contig_num = len(comp)
		contig_lengths = []

		for row in comp:
			block = row.split()
			lengths = [int(x) for x in block[1:6]]
			contig_lengths.append(lengths[0])
			total_gc += lengths[2] + lengths[3]
			total_non_ambig += sum(lengths[1:])
		
		
		total_length = sum(contig_lengths)
		longest_contig = max(contig_lengths)
		gc_content = total_gc / total_length if total_length else 0
		N_count = total_length - total_non_ambig
		N50 = self.get_N(contig_lengths, 50)
		N95 = self.get_N(contig_lengths, 95)
		
		
		with open(gc_out_file, "w") as g:
			wtr = csv.writer(g, delimiter="\t")
			wtr.writerow(["genome_size", "gc_content", "N_count", "contig_number", "longest_contig", "N50", "N95"])
			wtr.writerow([total_length, gc_content, N_count, contig_num, longest_contig, N50, N95])

		msg(f"Genomic stats computed: {gc_out_file}")

def main(args=None):
	GenomicStatsAnalysis().main(args)

if __name__ == "__main__":
	main(args)
