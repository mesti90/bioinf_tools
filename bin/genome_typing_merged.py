#!/usr/bin/python3

#TODO: limit singularity memory usage sensibly
#TODO: this should be a script only for genome typing. Another script should be added to the repository which processes different species further.
#E. coli scripts will come from the genome_typing.py: 	merge_tables(pargs.typing_table, pargs.sample_dates_locations, pargs.sample_sources_keywords, pargs.typing_table_with_metadata); filter_table(pargs.typing_table_with_metadata, pargs.filtered_table); 	create_prevalence_table(pargs.filtered_table, pargs.prevalence_table).
#Staphylococcus scripts will come further
#TODO: if typing result table exists, read the data from there, and only perform analysis for the missing tools


from pathlib import Path
import sys
import importlib
import argparse
import multiprocessing as mp
import random
import os
import gc
from concurrent.futures import ProcessPoolExecutor
import country_converter as coco
import pandas as pd
import numpy as np
import re
import gc
import psutil
import logging

#memory_logger = None
#
#def init_memory_logger():
#	global memory_logger
#	memory_logger = logging.getLogger("memory_logger")
#	memory_logger.setLevel(logging.INFO)
#	memory_log_handler = logging.FileHandler("memory_usage.log")
#	formatter = logging.Formatter("%(asctime)s [%(process)d] [%(levelname)s] %(message)s", "%Y-%m-%d %H:%M:%S")
#	memory_log_handler.setFormatter(formatter)
#	memory_logger.addHandler(memory_log_handler)
#
#init_memory_logger()
#

def log_memory(tag=""):
	return
	"""Log memory usage to a separate log file."""
	process = psutil.Process(os.getpid())
	mem = process.memory_info().rss / (1024 * 1024)  # Convert to MB
	log_message = f"{tag} - Process {os.getpid()} using {mem:.2f} MB"

	print(log_message)  # Still print to console
	memory_logger.info(log_message)  # Log to memory_usage.log
	
gc.set_threshold(500, 5, 5)


def parse_args(args=None):
	"""Parse cmdline arguments"""
	parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
	parser.add_argument("-n","--threads", help="Number of threads, if you run kraken, maximum: 8 (to avoid KRAKEN memory overhead)", type=int, default=8)
	parser.add_argument("-s","--samples", help="List of samples", default="samples.tsv")
	parser.add_argument("--species", choices=["ecoli","stapha"], required=True,  help="Specify the species: ecoli or stapha")
	parser.add_argument("-sample_dates_locations", help="File containing biosamples, collection dates, countries and cities", default="Metadata/biosamples.dates.locations.tsv")
	parser.add_argument("-exclude_samples", help="List of samples to exclude")
	parser.add_argument("-threads_per_sample", help="Threads allowed for one sample. Note that threads_per_sample * threads is maximum 48", type=int, default=4)
	#parser.add_argument("-kraken_threads",help="Maximum number of kraken instances", type=int, default=8)
	parser.add_argument("-t","--tools", help="Comma-separated list of tools to use", type=lambda x: x.split(','), default=None)
	parser.add_argument("-debug", help="Debug", action="store_true")
	parser.add_argument("-collect", help="Only collect avaiable results",action='store_true')
	parser.add_argument("-typing_table",help="Typing table",default="results/typing_results.tsv")
	parser.add_argument("-filtered_table",help="Filtered table",default="results/typing_results_filtered.tsv")
	parser.add_argument("-prevalence_table",help="Filtered table",default="results/typing_results_filtered_prevalence.tsv")
	parser.add_argument("-incidence", help="Optional incidence matrix file (incidence_matrix.tsv)", default="")
	parser.add_argument("-f","--force",help="Force overwriting typing table",action='store_true')
	return parser.parse_args(args)

def setup_environment():
	"""Set up the environment by dynamically modifying sys.path and importing basic_functions globally."""
	if hasattr(sys, 'argv') and sys.argv[0]:  # Check if running interactively or as a script
		script_path = Path(sys.argv[0]).resolve()
	else:
		script_path = Path(".").resolve()  # Fallback to the current directory for interactive sessions
	tools_path = str((script_path.parent.parent / "bioinf_tools/bin").resolve())
	if tools_path not in sys.path:
		sys.path.append(tools_path)
	global basic_functions
	basic_functions = importlib.import_module("basic_functions")
	globals().update({name: getattr(basic_functions, name) for name in dir(basic_functions) if not name.startswith("_")})

def import_module(module_name):
	globals()[module_name] = importlib.import_module(module_name)



class Sample:
	def __init__(self, **kwargs):
		self.genome = None
		for key, value in kwargs.items():
			setattr(self, key, value)
		self.unzipped_assembly = f"temp/assembly/{self.genome}.fna"
		self.orf = f"proteins/{self.genome}.faa"
		self.orf_gz = f"proteins/{self.genome}.faa.gz"

class Tool:
	def __init__(self, **kwargs):
		for key, value in kwargs.items():
			setattr(self, key, value)
		self.ready = False
		self.set_module()
		self.check_container()
	
	def check_container_sub(self,source, provider, version):
		container = os.path.join(self.container_dir, f"{provider}-{source}.{version}.sif")
		if not os.path.isfile(container):
			try:
				msg(f"Pulling {container}", onscreen=True)
				run_command(f"singularity pull -F {container} docker://{provider}/{source}:{version}")
			except Exception as e:
				msg("Error when trying to pull {container}", onscreen=True, log_level=logging.ERROR, color=Color.RED)
		return container
	
	def check_container(self):
		if self.docker_source and self.docker_provider and self.docker_version:
			if isinstance(self.docker_source, tuple):
				self.container = {}
				for s,p,v,key in zip(self.docker_source, self.docker_provider, self.docker_version, self.container_keys):
					self.container[key] = self.check_container_sub(s,p,v)
			else:
				self.container = self.check_container_sub(self.docker_source, self.docker_provider, self.docker_version)
	
	def set_db_name(self, name):
		self.db_name = name
	
	def set_module(self):
		self.module = globals().get(self.module_name, None)
	
	def __getattr__(self, name):
		"""Return None if an attribute is not found instead of raising an AttributeError."""
		return None


	def get_args(self):
		"""Convert the required and optional properties into command-line-style arguments.
		:return: A list of arguments."""
		args = []
		for key, value in vars(self).items():
			if value is not None:
				args.extend([f"-{key}", str(value)])

		return args

	def run(self,threads=1):
		"""Run the tool using its module and arguments."""
		if not self.ready:
			if debug:
				print(f"Running {self.name}")
			args = self.get_args()
			args.extend(["-threads", threads])
			self.module.main(args)
			self.ready = True
			msg(f"\033[92m{self.name} is ready\033[0m")
	
	def read_result(self):
		"""Attempts to read the result from the tool's module.
		   Returns None if the module is missing or does not have a `read_output` function.
		"""
		if hasattr(self, "module_name"):
			self.module = globals().get(self.module_name)  # Avoid KeyError with .get()
			
			if self.module and hasattr(self.module, "read_output"):  # Ensure module exists & has read_output
				return self.module.read_output(self.output)  # Execute read_output
			
		return None  # Explicitly return None when read_output is missing
	
def read_sample_table(filepath, exclude_file=None, sep="\t"):
	msg(f"Reading samples from {filepath}", onscreen=True, color=Color.YELLOW)
	df = pd.read_csv(filepath, sep=sep, comment="#")
	# Normalize column names: lowercase and replace spaces with underscores
	df.columns = df.columns.str.lower().str.replace(" ", "_")
	if exclude_file and os.path.isfile(exclude_file):
		with open(exclude_file) as f:
			exclude_samples = set(line.strip().split()[0] for line in f if line.strip())
	else:
		exclude_samples = set()
	
	seen_samples = set()
	samples = []
	
	for row in df.to_dict(orient="records"):
		sample_name = row.get("genome")  # Adjust the key if the column name is different
		if sample_name and sample_name not in exclude_samples and sample_name not in seen_samples:
			samples.append(Sample(**row))
			seen_samples.add(sample_name)

	msg(f"Processing {len(samples)} samples",onscreen=True,color=Color.YELLOW)
	return samples

def set_tools(species=None, sample=None,threads=1, selected_tools=None):
	genome = sample.genome if sample else ""
	assembly = sample.assembly if sample else ""
	unzipped_assembly = sample.unzipped_assembly if sample else ""
	orf = sample.orf if sample else ""
	type_dir = "types"
	container_dir = "/node10_R10/vasarhelyib/containers"
	db_dir = "/node8_R10/kintses_lab/databases"
	
	
	common_tools = {
		"calculate_N95": Tool(name="N95", module_name="calculate_N", assembly=assembly, genome=genome,
			output=os.path.join("types", "calculate_N95", f"{genome}.calculate_N95.tsv"), N=95),
		"calculate_N50": Tool(name="N50", module_name="calculate_N", assembly=assembly, genome=genome,
			output=os.path.join("types", "calculate_N50", f"{genome}.calculate_N50.tsv"), N=50),
		"gc_content": Tool(name="gc_content", module_name="gc_content", assembly=assembly, genome=genome,
			output=os.path.join("types", "gc_content", f"{genome}.gc_content.tsv"),
			docker_provider="staphb", docker_source="seqtk", docker_version="1.4", container_dir=container_dir),
		"defensefinder": Tool(name="defensefinder", module_name="defensefinder", assembly=assembly, genome=genome,
			output=os.path.join("types", "defensefinder", f"{genome}.defensefinder.tsv"), threads=threads, 
			db_path=os.path.join(db_dir, "defensefinder"),
			docker_provider="mesti90", docker_source="defensefinder", docker_version="1.0", container_dir=container_dir),
		"orf_predict": Tool(name="orf_predict", module_name="orf_predict", assembly=unzipped_assembly, genome=genome,
			output=orf, docker_provider="staphb", docker_source="emboss", docker_version="6.6.0", container_dir=container_dir),
		"cardresblast": Tool(name="cardresblast", module_name="diamond_blastp", assembly=orf, genome=genome,
			output=os.path.join("types", "cardresblast", f"{genome}.cardresblast.tsv"),
			docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), container_keys=("diamond", "emboss"), container_dir=container_dir,
			aa=True, db_path=os.path.join(db_dir,"cardres","v250203"), db_name="cardres.dmnd", threads=threads),
		"kraken": Tool(name="kraken", module_name="kraken", assembly=unzipped_assembly, genome=genome,
			output=os.path.join("types", "kraken", f"{genome}.kraken.tsv"), db_path=os.path.join(db_dir,"kraken2"), db_name="bacteria_v230502", threads=threads,
			docker_provider="staphb", docker_source="kraken2", docker_version="2.1.3", container_dir=container_dir),
		"genomad": Tool(name="genomad", module_name="genomad", assembly=assembly, genome=genome,
			output=os.path.join("types", "genomad", f"{genome}.genomad.tsv"), db_path=os.path.join(db_dir,"genomad","genomad_v1.7"), threads=threads,
			docker_provider="antoniopcamargo", docker_source="genomad", docker_version="1.8.1", container_dir=container_dir),
	}
	tools_different_databases = {
		"busco": Tool(name="busco", module_name="busco", assembly=unzipped_assembly, genome=genome,
			output=os.path.join(type_dir, "busco", f"{genome}.busco.tsv"), db_path=os.path.join(db_dir, "busco"), db_name="*", threads=threads,
			docker_provider="ezlabgva", docker_source="busco", docker_version="v5.8.2_cv1", container_dir = container_dir),
		"mlst": Tool(name="mlst", module_name="mlst", assembly=unzipped_assembly, genome=genome,
			output=os.path.join(type_dir, "mlst", f"{genome}.mlst.tsv"), db_path=os.path.join(db_dir, "mlst", "mlst_db"), db_name="*",
			docker_provider="mesti90", docker_source="mlst", docker_version="1.0", container_dir = container_dir),
		"amrfinder": Tool(name="amrfinder", module_name="amrfinder", assembly=assembly, genome=genome,
			output=os.path.join(type_dir, "amrfinder", f"{genome}.amrfinder.tsv"),
			docker_provider="ncbi", docker_source="amr", docker_version="4.0.15-2024-12-18.1", container_dir = container_dir, db_name="*", threads=threads),
		"virulencefinder": Tool(name="virulencefinder", module_name="virulencefinder", assembly=unzipped_assembly, genome=genome,
			output=os.path.join(type_dir, "virulencefinder", f"{genome}.virulencefinder.tsv"), db_name="*",
			docker_provider="mesti90", docker_source="virulencefinder", docker_version="1.0", container_dir = container_dir),
	}
	if species == "stapha":
		tools_different_databases["busco"].set_db_name("staphylococcus_odb12")
		tools_different_databases["mlst"].set_db_name("saureus")
		tools_different_databases["amrfinder"].set_db_name("Staphylococcus_aureus")
		tools_different_databases["virulencefinder"].set_db_name("s.aureus_exoenzyme,s.aureus_hostimm,s.aureus_toxin")
	elif species == "ecoli":
		tools_different_databases["busco"].set_db_name("enterobacteriaceae_odb12")
		tools_different_databases["mlst"].set_db_name("ecoli")
		tools_different_databases["amrfinder"].set_db_name("Escherichia")
		tools_different_databases["virulencefinder"].set_db_name("virulence_ecoli,stx")
	
	species_tools = {
	"stapha":
		{
		"spatyper": Tool(name="spatyper", module_name="spatyper", assembly=unzipped_assembly, genome=genome,
			output=os.path.join(type_dir, "spatyper", f"{genome}.spatyper.tsv"), db_path=os.path.join(db_dir, "spatyper", "spatyper_db_20250226"), 
			docker_provider="mesti90", docker_source="spatyper", docker_version="1.0", container_dir = container_dir),
		"sccmec": Tool(name="sccmec", module_name="sccmec", assembly=unzipped_assembly, genome=genome,
			output=os.path.join(type_dir, "sccmec", f"{genome}.sccmec.tsv"),
			docker_provider="mesti90", docker_source="sccmec", docker_version="1.0", container_dir = container_dir),
		},
	"ecoli":
		{
		"serotypefinder": Tool(name="serotypefinder", module_name="serotypefinder", assembly=unzipped_assembly, genome=genome,
			output=os.path.join(type_dir, "serotypefinder", f"{genome}.serotypefinder.tsv"), db_path=os.path.join(db_dir, "serotypefinder", "serotypefinder_db"),
			docker_provider="mesti90", docker_source="serotypefinder", docker_version="1.0", container_dir = container_dir),
		"papG": Tool(name="papG", module_name="diamond_blastp", assembly=orf, genome=genome,
			output=os.path.join("types", "papG", f"{genome}.papG.tsv"),
			docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), container_keys=("diamond", "emboss"), container_dir=container_dir,
			aa=True, db_path=os.path.join(db_dir,"E_coli_genes","papG"), db_name="papG.dmnd", threads=threads),
		"ectyper": Tool(name="ectyper", module_name="ectyper", assembly=unzipped_assembly, genome=genome,
			output=os.path.join(type_dir, "ectyper", f"{genome}.ectyper.tsv"), docker_provider="hunyaa", docker_source="ectyper", docker_version="1.0", container_dir = container_dir),
		}
	}
	
	
	all_tools = {**common_tools, **tools_different_databases, **species_tools[species]}
	
	if hasattr(sample, "tools_to_run"):
		tools_to_return = { tool: all_tools[tool] for tool in sample.tools_to_run if tool in all_tools }
	elif selected_tools:
		tools_to_return = {tool: all_tools[tool] for tool in selected_tools}
	else:
		tools_to_return = all_tools.copy()
	
	if any(getattr(tool, "aa", False) for tool in tools_to_return.values()):
		if "orf_predict" not in tools_to_return:
			if not os.path.isfile(all_tools["orf_predict"].output):
				tools_to_return["orf_predict"] = all_tools["orf_predict"]

	return tools_to_return, all_tools

def install_databases(tools):
	msg("Checking databases", onscreen=True, color=Color.YELLOW)
	for key,tool in tools.items():
		module = tool.module
		importlib.reload(module)
		required_args = ["db_path", "db_name","container"]  # List of attributes to check
		if hasattr(module, "install_database"):
			kwargs = {arg: getattr(tool, arg) for arg in required_args if hasattr(tool, arg)}
			print(f"Checking/installing database for {module.module_name}")
			module.install_database(**kwargs)

def read_sample_results(sample):
	"""Reads typing results for a single sample and returns its structured data."""
	_, tools = set_tools(sample)
	genome_stats = {"Assembly":sample.genome}
	
	# Read the basic statistics
	stats_file = f"Statistics/{sample.genome}.stats.tsv"
	if os.path.exists(stats_file):
		stats_data = read_oneliner_table(stats_file)
		genome_stats.update(stats_data)
	else:
		stats_data = {}  # Empty if file not found

	# Track column headers dynamically per tool
	header_entries = OrderedDict({"stats": list(stats_data.keys())})

	for tool_name, tool in tools.items():
		tool_data = tool.read_result()  # Read the result
		if tool_data is not None:
			header_entries[tool.name] = list(tool_data.keys())  # Store column order for the tool
			genome_stats.update(tool_data)  # Add tool data to genome_stats

	return sample.genome, genome_stats, header_entries



def write_typing_results(results_dict, sample_dates_locations, outfile):
	"""Writes the final aggregated typing results."""
	
	meta_cols = []
	date_loc_dict = {}
	
	if sample_dates_locations:
		try:
			msg(f"Reading {sample_dates_locations}")
			df = pd.read_csv(sample_dates_locations, sep="\t", dtype=str).fillna("")
			meta_cols = [col for col in df.columns if col != "BioSample"] + ["UNRegion"]
			date_loc_dict = {row["BioSample"]: row.drop("BioSample").tolist() for _, row in df.iterrows()}
		except Exception as e:
			msg(f"Warning: Unable to read {sample_dates_locations} ({e}). Skipping metadata addition.")
			meta_cols = []
			date_loc_dict = {}
		
	# Collect all possible headers dynamically across all samples
	all_headers = OrderedDict({"Assembly": []})  # Ensure "Assembly" is always first
	for _, headers in results_dict.values():  # Extract header_entries from results
		for tool, columns in headers.items():
			if tool not in all_headers:
				all_headers[tool] = columns  # Keep tool-specific columns together

	# Generate final column order
	
	typing_cols = []
	for tool, columns in all_headers.items():
		typing_cols.extend(columns)  # Append tool-specific columns

	final_header = ["Assembly"] + meta_cols + typing_cols
	
	# Write results to file
	with open(outfile, "w", newline="") as g:
		writer = csv.DictWriter(g, delimiter="\t", fieldnames=final_header, extrasaction="ignore")
		writer.writeheader()

		for genome, (sample_data, _) in results_dict.items():
			# Replace any nan (from empty tool outputs) with "NA"
			for field in final_header:
				if field not in sample_data or sample_data[field] is None or str(sample_data[field]) == "nan":
					sample_data[field] = "NA"
			
			if meta_cols:
				date_loc_data = date_loc_dict.get(sample_data.get("BioSample", ""), ["NA"]*len(meta_cols))
				for col, val in zip(meta_cols, date_loc_data):
					sample_data[col] = val if val != "" else "NA"
				region = coco.convert(sample_data.get('country',''),to="UNRegion")
				if region == "not found":
					region = "NA"
				sample_data["UNRegion"] = region
						
			writer.writerow(sample_data)  # Write sample data row by row

	msg(f"Ready with {outfile}")
		

def process_typing_results_for_all_samples(samples, dates_and_locations=None, selected_tools=None, num_workers=8, output_file=None, force=False):
	"""Parallelized processing of samples."""
	if not force and os.path.isfile(output_file):
		msg(f"{output_file} is ready, skip reading typing results", onscreen=True)
		return
	msg(f"Collecting results for {len(samples)} samples", onscreen=True, color=Color.YELLOW)
	
	mkdir_force(os.path.dirname(output_file))
	
	# Use a Manager dict to store results safely across processes
	manager = mp.Manager()
	results_dict = manager.dict()

	with ProcessPoolExecutor(max_workers=num_workers) as executor:
		futures = {executor.submit(read_sample_results, sample, selected_tools): sample.genome for sample in samples}

		for future in futures:
			genome, sample_stats, headers = future.result()
			results_dict[genome] = (sample_stats, headers)

	# Writing results after parallel processing
	msg(f"Writing results to {output_file}",onscreen=True, color=Color.MAGENTA)
	write_typing_results(results_dict, dates_and_locations, output_file)

def wait_for_memory():
	while psutil.virtual_memory().percent > 80:  # Wait if RAM usage >80%
		log_memory("Waiting for memory to free up")
		time.sleep(2)  # Wait 2 seconds and recheck
	
def process_sample(sample, threads = 1, selected_tools=None,species=None):
	tools, _ = set_tools(sample=sample,selected_tools=selected_tools, species=species)
	if not len(tools):
		return
	msg(f"{sample.genome}: running {len(tools)} tool(s): {','.join(tools.keys())}",onscreen=True,color=Color.CYAN)
	log_memory(f"Before processing {sample.genome}")
	
	gunzip_needed = False
	for tool in tools.values():
		if hasattr(tool, "assembly") and tool.assembly == sample.unzipped_assembly:
			gunzip_needed = True
	
	if not check_gz_integrity(sample.assembly):
		msg(f"{sample.genome}: ERROR. {sample.assembly} is corrupt", color=Color.RED)
		return
	
	if gunzip_needed:
		gunzip(sample.assembly, sample.unzipped_assembly)
	
	if "orf_predict" in tools and not os.path.isfile(tools['orf_predict'].output):
		tools['orf_predict'].run()
	
	tools_random_order = list(tools.items()).copy()
	random.shuffle(tools_random_order)
	
	
	
	for _,tool in tools_random_order:
		msg(f"{sample.genome}: starting {tool.module_name} with {threads} threads", color=Color.CYAN) 
		#?if tool.module_name == "kraken":
		#?	tool.run(threads=threads)
		#?else:
		tool.run(threads=threads)
		gc.collect()
		log_memory(f"After running {tool.module_name}")
		msg(f"{sample.genome}: ready with {tool.module_name}", color=Color.GREEN) 
	
	msg(f"{sample.genome}: ready", onscreen=True, color=Color.YELLOW)
	gc.collect()
	log_memory(f"After processing {sample.genome}")
	


def validate_tools(tools):
	problematic_modules = set()  # Store modules that failed to import
	wrong_modules = set()  # Store modules that failed the `check_install`
	modules_to_check = set()  # To avoid duplicate checks

	for _, tool in tools.items():
		#try:
			tool.check_container()
			module = import_module(tool.module_name)
			if hasattr(module, "check_install") and module not in modules_to_check:
				modules_to_check.add(module)
				if not module.check_install():
					wrong_modules.add(tool.module_name)
		#except Exception as e:
		#	problematic_modules.add(tool.module_name)
	
	
	# Report problematic modules
	if problematic_modules:
		print("The following modules were impossible to import:")
		for mod in problematic_modules:
			print(f"- {mod}")

	# Report modules with installation issues
	if wrong_modules:
		print("Unfortunately, the underlying software(s) for the following modules are not found:")
		for mod in wrong_modules:
			print(f"- {mod}")

	# Return results
	return not(len(problematic_modules) + len(wrong_modules))


def print_tools(tools):
	toolnames = ", ".join(tool.name for tool in tools.values())
	msg(f"The following tool(s) will be applied: {toolnames}", onscreen=True, color=Color.MAGENTA)

def worker(queue):
	log_memory("Worker started")
	while True:
		args = queue.get()
		if args is None:
			break  # Exit signal
		log_memory("Before processing")
		process_sample(*args)
		log_memory("After processing")

def process_all_samples(samples, pargs):
	total_samples = len(samples)
	if (concurrence := min(total_samples, pargs.threads)) * pargs.threads_per_sample  > 48:
		pargs.threads_per_sample = max(1, 48 // concurrence)
	
	random.shuffle(samples)
	
	msg(f"Processing {total_samples} sample(s) with {pargs.threads} thread(s), using {pargs.threads_per_sample} thread(s) per sample", onscreen=True, color=Color.YELLOW)
	
	run_args = [(sample, pargs.threads_per_sample, pargs.tools, pargs.species) for sample in samples]
	
	if debug or pargs.threads == 1:
		for arg in run_args:
			process_sample(*arg)
		
		return
		
	queue = mp.Queue(maxsize=5)
	num_workers = min(pargs.threads, mp.cpu_count() // 2)
	workers = []
	
	for _ in range(num_workers):
		p = mp.Process(target=worker, args=(queue,))
		p.start()
		workers.append(p)
	
	batch_size = 10
	for i in range(0, len(samples), batch_size):
		wait_for_memory()
		for sample in samples[i:i + batch_size]:
			queue.put((sample, pargs.threads_per_sample, pargs.tools, pargs.species))
		time.sleep(0.1)  # Small delay to allow processing and free memory

	# Send termination signals
	for _ in range(num_workers):
		queue.put(None)
	
	for p in workers:
		p.join()
		
	
def drop_outliers(data, column_method_pairs):
	# Create a copy to avoid modifying the original dataframe
	
	# Dictionary to store valid indices for each outlier removal step
	valid_indices = {col: data.index for col, _ in column_method_pairs}

	for column, method in column_method_pairs:
		# Ensure numeric dtype
		data[column] = pd.to_numeric(data[column], errors='coerce')
		
		
		Q1 = data[column].quantile(0.25)
		Q3 = data[column].quantile(0.75)
		IQR = Q3 - Q1

		if method == "high":
			valid_indices[column] = data[data[column].ne("") & (data[column] <= Q3 + 1.5 * IQR)].index
		elif method == "low":
			valid_indices[column] = data[data[column].ne("") & (data[column] >= Q1 - 1.5 * IQR)].index
		elif method == "middle":
			valid_indices[column] = data[data[column].ne("") &  (data[column] >= Q1) & (data[column] <= Q3)].index

	# Keep only rows that passed **all** outlier filtering steps
	common_indices = sorted(set.intersection(*map(set, valid_indices.values())))
	return data.loc[common_indices]

def filter_table(typing_table: str, filtered_table: str):
	if os.path.isfile(filtered_table):
		msg(f"{filtered_table} is ready, skip filtering", onscreen=True)
		return
	# Load the data
	df_original = pd.read_csv(typing_table, sep="\t").fillna("")
	df_original.loc[:, 'N Count/Genome Size'] = df_original['N Count'] / df_original['Genome Size']
	df_original['mlst_1'] = df_original['mlst_1'].astype(str).str.replace(r'\D', '', regex=True)

	# Define outlier removal rules
	outlier_rules = [
		('kraken2_taxid_freq', 'high'),
		('N Count/Genome Size', 'low'),
		('Contig Number', 'low'),
		('Genome Size', 'high'),
		('calculate_N95', 'high'),
		('calculate_N50', 'high'),
		('gc_content', 'middle')
	]

	# Apply outlier filtering **independently for each column**
	df_cleaned = drop_outliers(df_original, outlier_rules)

	# Apply filtering criteria after outlier removal
	df_filtered = df_cleaned[
		df_cleaned['mlst'].ne("") &  # Excludes empty and NA values
		(df_cleaned['kraken2_taxid'] == 562) &
		(df_cleaned['Average Coverage'] >= 25) &
		(df_cleaned['busco'] >= 95)
	]

	# Save the filtered table
	df_filtered.to_csv(filtered_table, index=False, sep="\t")
	print(f"Filtered data saved to {filtered_table}")
	


def create_prevalence_table(intable, outtable):
	df = pd.read_csv(intable, sep="\t")
	# Combine mlst_1, H-type, and O-type into a single column
	df['combined_type'] = "ST" + df[['mlst_1', 'H-type', 'O-type']].astype(str).agg('_'.join, axis=1)
	
	# Create prevalence table by counting occurrences
	prevalence_table = df.pivot_table(index='country', columns='combined_type', aggfunc='size', fill_value=0)
	prevalence_table["Total"] = prevalence_table.sum(axis=1)
	prevalence_table.loc["Total"] = prevalence_table.sum()
	prevalence_table.to_csv(outtable, sep="\t")
	msg(f"Ready with {outtable}", onscreen=True, color=Color.CYAN)


def collect_typing_results(samples, num_workers=8, output_file=None):
	"""Parallelized processing of samples."""
	if os.path.isfile(output_file):
		msg(f"{output_file} is ready, skip reading typing results", onscreen=True)
		return
	msg(f"Collecting results for {len(samples)} samples", onscreen=True, color=Color.YELLOW)
	
	mkdir_force(os.path.dirname(output_file))
	
	
	# Use a Manager dict to store results safely across processes
	manager = mp.Manager()
	results_dict = manager.dict()

	with ProcessPoolExecutor(max_workers=num_workers) as executor:
		futures = {executor.submit(read_sample_results, sample): sample.genome for sample in samples}

		for future in futures:
			genome, sample_stats, headers = future.result()
			results_dict[genome] = (sample_stats, headers)

	# Writing results after parallel processing
	msg(f"Writing results to {output_file}",onscreen=True, color=Color.MAGENTA)
	all_headers = OrderedDict({"Assembly": []})  # Ensure "Assembly" is always first
	for _, headers in results_dict.values():  # Extract header_entries from results
		for tool, columns in headers.items():
			if tool not in all_headers:
				all_headers[tool] = columns  # Keep tool-specific columns together

	# Generate final column order
	
	typing_cols = []
	for tool, columns in all_headers.items():
		typing_cols.extend(columns)  # Append tool-specific columns

	final_header = ["Assembly"]  + typing_cols
	
	# Write results to file
	with open(outfile, "w", newline="") as g:
		writer = csv.DictWriter(g, delimiter="\t", fieldnames=final_header, extrasaction="ignore")
		writer.writeheader()

		for genome, (sample_data, _) in results_dict.items():
			# Replace any nan (from empty tool outputs) with "NA"
			for field in final_header:
				if field not in sample_data or sample_data[field] is None or str(sample_data[field]) == "nan":
					sample_data[field] = "NA"
			writer.writerow(sample_data)  # Write sample data row by row

	msg(f"Ready with {outfile}")


	

def main(args=None):
	#global semaphore
	global debug
	pargs = parse_args(args)
	#if pargs.threads > 8:
	#	pargs.threads = 8
	debug = pargs.debug
	setup_environment()
	init_logging()
	tools, default_tools = set_tools(selected_tools=pargs.tools, species = pargs.species)
	msg("Validating tools", onscreen=True, color=Color.YELLOW)
	if not validate_tools(tools):
		exit()
	for tool in tools.values():
		tool.set_module()
	
	if pargs.incidence and os.path.exists(pargs.incidence):
		samples = []
		all_samples = []
		with open(pargs.incidence, "r", newline="") as f:
			reader = csv.DictReader(f, delimiter="\t")
			for row in reader:
				genome = row["Genome"]
				tools_to_run = [tool for tool, val in row.items() if tool != "Genome" and (val=="0" or val==0)]
				sample = Sample(genome=genome)
				sample.assembly = os.path.join("Assemblies", f"{genome}.fna.gz")
				sample.tools_to_run = tools_to_run
				all_samples.append(sample)
	else:
		all_samples = read_sample_table(pargs.samples, pargs.exclude_samples)
		# Determine list of tools to check: use provided tools or default list
		tool_list = pargs.tools if pargs.tools else default_tools
		for sample in all_samples:
			sample.tools_to_run = []
			for tool in tool_list:
				if not (os.path.exists(os.path.join("types",tool,f"{sample.genome}.{tool}.tsv")) or ((tool=="orf_predict") and  os.path.exists(os.path.join("proteins",f"{sample.genome}.faa")))):
					sample.tools_to_run.append(tool)
		
	#complete_samples = [s for s in all_samples if not s.tools_to_run]
	# Report how many samples still need processing and total missing tools
	pending_samples = [s for s in all_samples if s.tools_to_run]
	total_tools = sum(len(s.tools_to_run) for s in pending_samples)
	msg(f"{len(pending_samples)} samples will be analysed, and {total_tools} tools will be run in total.", onscreen=True, color=Color.MAGENTA)

	if not pargs.collect:
		print_tools(tools)
		install_databases(tools)
		process_all_samples(pending_samples, pargs)
	
	#!collect_typing_results(all_samples, pargs.threads, pargs.typing_table)

if __name__ == "__main__":
	main()
	
