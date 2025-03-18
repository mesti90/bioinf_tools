#!/usr/bin/python3

#TODO: limit singularity memory usage sensibly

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
import pickle
from orderedset import OrderedSet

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
	parser.add_argument("-c","--collect", help="Only collect available results",action='store_true')
	parser.add_argument("-o","--typing_table",help="Typing table",default="results/typing_results.tsv")
	parser.add_argument("-typing_table_with_metadata",help="Typing table",default="results/typing_results.metadata.tsv")
	parser.add_argument("-filtered_table",help="Filtered table",default="results/typing_results_filtered.tsv")
	parser.add_argument("-prevalence_table",help="Filtered table",default="results/typing_results_filtered_prevalence.tsv")
	parser.add_argument("-incidence", help="Optional incidence matrix file (incidence_matrix.tsv)", default="")
	parser.add_argument("-f","--force",help="Force overwriting typing table",action='store_true')
	parser.add_argument("-sample_sources_keywords", help="File containing biosamples, collection dates, countries and cities", default="Metadata/urinary.selected_biosamples.sources_and_keywords.20250307.tsv")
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
		self.check_container()
		type_dir = "types"
		if self.module_name is None:
			self.module_name = self.name
		self.set_module()
		if self.output is None:
			if self.genome:
				self.output = os.path.join(type_dir, self.name, f"{self.genome}.{self.name}.tsv")
			else:
				self.output = os.path.join(type_dir, self.name, f"*.{self.name}.tsv")
		if self.outtype is None:
			self.outtype = "tsv"
		if self.sort is None:
			self.sort = False
		if self.add_toolname is None:
			self.add_toolname = False
	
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
	if "genome" not in df.columns or "assembly" not in df.columns:
		msg(f"Error: {filepath} should contain a Genome and an Assembly column. Please edit accordingly.",color=Color.RED)
		return False
		
	if exclude_file and os.path.isfile(exclude_file):
		with open(exclude_file) as f:
			exclude_samples = set(line.strip().split()[0] for line in f if line.strip())
	else:
		exclude_samples = set()
	
	seen_samples = set()
	samples = []

		
	for row in df.to_dict(orient="records"):
		sample_name = row.get('genome')  # Adjust the key if the column name is different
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
		"calculate_N95": Tool(name="calculate_N95", module_name="calculate_N", assembly=assembly, genome=genome, N=95, outtype="str"),
		"calculate_N50": Tool(name="calculate_N50", module_name="calculate_N", assembly=assembly, genome=genome, N=50, outtype="str"),
		"gc_content": Tool(name="gc_content", assembly=assembly, genome=genome, docker_provider="staphb", docker_source="seqtk", docker_version="1.4", container_dir=container_dir, outtype="str"),
		"defensefinder": Tool(name="defensefinder", assembly=unzipped_assembly, genome=genome, threads=threads, db_path=os.path.join(db_dir, "defensefinder"),
			docker_provider="mesti90", docker_source="defensefinder", docker_version="1.0", container_dir=container_dir),
		"orf_predict": Tool(name="orf_predict", assembly=unzipped_assembly, genome=genome, output=orf, docker_provider="staphb", docker_source="emboss", docker_version="6.6.0", container_dir=container_dir, outtype="-"),
		"cardresblast": Tool(name="cardresblast", module_name="diamond_blastp", assembly=orf, genome=genome,
			docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), container_keys=("diamond", "emboss"), container_dir=container_dir, aa=True, db_path=os.path.join(db_dir,"cardres","v250203"), db_name="cardres.dmnd", threads=threads, outtype="str"),
		"kraken": Tool(name="kraken", assembly=unzipped_assembly, genome=genome,
			db_path=os.path.join(db_dir,"kraken2"), db_name="bacteria_v230502", threads=threads,
			docker_provider="staphb", docker_source="kraken2", docker_version="2.1.3", container_dir=container_dir),
		"genomad": Tool(name="genomad", assembly=assembly, genome=genome,
			db_path=os.path.join(db_dir,"genomad","genomad_v1.7"), threads=threads,
			docker_provider="antoniopcamargo", docker_source="genomad", docker_version="1.8.1", container_dir=container_dir),
	}
	tools_different_databases = {
		"busco": Tool(name="busco", assembly=unzipped_assembly, genome=genome,
			db_path=os.path.join(db_dir, "busco"), db_name="*", threads=threads,
			docker_provider="ezlabgva", docker_source="busco", docker_version="v5.8.2_cv1", container_dir = container_dir, outtype="str"),
		"mlst": Tool(name="mlst", assembly=unzipped_assembly, genome=genome,
			db_path=os.path.join(db_dir, "mlst", "mlst_db"), db_name="*",
			docker_provider="mesti90", docker_source="mlst", docker_version="1.0", container_dir = container_dir, outtype="str"),
		"amrfinder": Tool(name="amrfinder", assembly=assembly, genome=genome,
			docker_provider="ncbi", docker_source="amr", docker_version="4.0.15-2024-12-18.1", container_dir = container_dir, db_name="*", threads=threads, sort=True, add_toolname=True),
		"virulencefinder": Tool(name="virulencefinder", assembly=unzipped_assembly, genome=genome,
			db_name="*", docker_provider="mesti90", docker_source="virulencefinder", docker_version="1.0", container_dir = container_dir, outtype="str"),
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
		"spatyper": Tool(name="spatyper", assembly=unzipped_assembly, genome=genome,
			db_path=os.path.join(db_dir, "spatyper", "spatyper_db_20250226"), 
			docker_provider="mesti90", docker_source="spatyper", docker_version="1.0", container_dir = container_dir, outtype="str"),
		"sccmec": Tool(name="sccmec", assembly=unzipped_assembly, genome=genome,
			docker_provider="mesti90", docker_source="sccmec", docker_version="1.0", container_dir = container_dir),
		"cap": Tool(name="cap", assembly=orf, genome=genome, docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), container_keys=("diamond", "emboss"), container_dir=container_dir, aa=True, db_path=os.path.join(db_dir,"S_aureus_genes","cap_genes"), db_name="cap_genes.dmnd", threads=threads),
		},
	"ecoli":
		{
		"serotypefinder": Tool(name="serotypefinder", assembly=unzipped_assembly, genome=genome,
			db_path=os.path.join(db_dir, "serotypefinder", "serotypefinder_db"),
			docker_provider="mesti90", docker_source="serotypefinder", docker_version="1.0", container_dir = container_dir),
		"papG": Tool(name="papG", module_name="diamond_blastp", assembly=orf, genome=genome,
			docker_provider=("buchfink", "staphb"), docker_source=("diamond", "emboss"), docker_version=("2.1.11", "6.6.0"), container_keys=("diamond", "emboss"), container_dir=container_dir,
			aa=True, db_path=os.path.join(db_dir,"E_coli_genes","papG"), db_name="papG.dmnd", threads=threads, outtype="str"),
		"ectyper": Tool(name="ectyper", assembly=unzipped_assembly, genome=genome,
			docker_provider="hunyaa", docker_source="ectyper", docker_version="1.0", container_dir = container_dir),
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
		module_name = tool.module_name
		import_module(module_name)
		required_args = ["db_path", "db_name","container"]  # List of attributes to check
		module = globals().get(module_name)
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
	msg(f"Filtering {typing_table}", onscreen=True, color=Color.YELLOW)
	# Load the data
	df_original = pd.read_csv(typing_table, sep="\t", dtype=str).fillna("")
	df_original.loc[:, 'N Count/Genome Size'] = df_original['N Count'].astype(float) / df_original['Genome Size'].astype(float)
	df_original['mlst'] = df_original['mlst'].astype(str).str.replace(r'\D', '', regex=True)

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
		(df_cleaned['kraken2_taxid'].astype(str) == "562") &
		(df_cleaned['Average Coverage'].astype(float) >= 25) &
		(df_cleaned['busco'].astype(float) >= 95)
	]

	# Save the filtered table
	df_filtered.to_csv(filtered_table, index=False, sep="\t")
	msg(f"Filtered data saved to {filtered_table}", onscreen=True)
	


def create_prevalence_table(intable, outtable):
	df = pd.read_csv(intable, sep="\t")
	# Combine mlst_1, H-type, and O-type into a single column
	df['combined_type'] = "ST" + df[['mlst', 'H-type', 'O-type']].astype(str).agg('_'.join, axis=1)
	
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

def merge_str_out(tool_output, tool_name, samples, outtable):
	rows = [["Genome", tool_name]]
	for sample in samples:
		src = tool_output.replace("*",sample.genome)
		if os.path.isfile(src) and os.path.getsize(src):
			with open(src) as f:
				out = f.read().strip()
		else:
			out = "NA"
		rows.append([sample.genome, out])
	with open(outtable, "w") as g:
		wtr = csv.writer(g, delimiter="\t")
		wtr.writerows(rows)

def merge_tsv_out(tool_output, tool_name, samples, outtable, add_toolname=False, sort = False):
	data_frames = []
	all_columns = OrderedSet(["Genome"])
	for sample in samples:
		src = tool_output.replace("*",sample.genome)
		if os.path.isfile(src) and os.path.getsize(src):
			try:
				df = pd.read_csv(src, sep = "\t")
				all_columns.update(df.columns)
			except Exception as e:
				df = pd.DataFrame()
		else:
			df = pd.DataFrame()
		df.insert(0, "Genome", sample.genome)
		data_frames.append(df)
	if not all_columns:
		all_columns = ["Genome"]
	
	if sort:
		all_columns = ["Genome"] + sorted(col for col in all_columns if col != "Genome")
	
	if data_frames:
		final_df = pd.concat([df.reindex(columns=all_columns, fill_value="NA") for df in data_frames], ignore_index=True)
		if add_toolname:
			final_df.columns = ["Genome"] + [f"{tool_name}|{col}" for col in final_df.columns if col != "Genome"]
		final_df.to_csv(outtable, sep="\t", index=False)

def collect_results_for_tool(tool_name, tool_output, tool_outtype, force = False, sort = False, add_toolname = False, samples=None, outtable=None,):
	if outtable is None:
		outtable = os.path.join("types",f"{tool_name}.tsv")
	
	if not force and os.path.isfile(outtable):
		msg(f"{tool_name}: skipping collection, {outtable} already exists", onscreen=True, color = Color.BLUE)
		return
	msg(f"Collecting results for {tool_name}", onscreen=True, color=Color.YELLOW)
	
	if tool_outtype == "str":
		merge_str_out(tool_output, tool_name, samples, outtable)
	elif tool_outtype == "tsv":
		merge_tsv_out(tool_output, tool_name, samples, outtable, add_toolname, sort)
	
	msg(f"{tool_name}: typing results are written to {outtable}", onscreen=True, color=Color.GREEN)

def collect_results_for_all_tools(tools, samples, threads, force):
	arg_list = [(tool.name, tool.output, tool.outtype, force, tool.sort, tool.add_toolname, samples,) for tool in tools]
	if debug:
		for args in arg_list:
			collect_results_for_tool(*args)
	else:
		with mp.Pool(threads) as pool:
			pool.starmap(collect_results_for_tool, arg_list)
			

def initialize_tools(pargs, validate = True):
	tools, default_tools = set_tools(selected_tools=pargs.tools, species = pargs.species)
	
	if validate:
		msg("Validating tools", onscreen=True, color=Color.YELLOW)
		if not validate_tools(tools):
			exit()
	for tool in tools.values():
		tool.set_module()
	
	return tools, default_tools

def load_samples(pargs, default_tools):
	if pargs.incidence and os.path.exists(pargs.incidence):
		return read_incidence_file(pargs.incidence)
	return determine_samples(pargs, default_tools)


def read_incidence_file(incidence_file):
	samples = []
	with open(incidence_file, "r", newline="") as f:
		reader = csv.DictReader(f, delimiter="\t")
		for row in reader:
			genome = row["Genome"]
			tools_to_run = [tool for tool, val in row.items() if tool != "Genome" and (val == "0" or val == 0)]
			sample = Sample(genome=genome)
			sample.assembly = os.path.join("Assemblies", f"{genome}.fna.gz")
			sample.tools_to_run = tools_to_run
			samples.append(sample)
	return samples

def determine_samples(pargs, default_tools):
	all_samples = read_sample_table(pargs.samples, pargs.exclude_samples)
	if not all_samples:
		return False
	tool_list = pargs.tools if pargs.tools else default_tools
	for sample in all_samples:
		sample.tools_to_run = []
		for tool in tool_list:
			tool_output_path = os.path.join("types", tool, f"{sample.genome}.{tool}.tsv")
			if not (os.path.exists(tool_output_path) or (tool == "orf_predict" and os.path.exists(os.path.join("proteins", f"{sample.genome}.faa")))):
				sample.tools_to_run.append(tool)
	return all_samples

def filter_pending_samples(all_samples):
	pending_samples = [s for s in all_samples if s.tools_to_run]
	total_tools = sum(len(s.tools_to_run) for s in pending_samples)
	msg(f"{len(pending_samples)} samples will be analysed, and {total_tools} tools will be run in total.", onscreen=True, color=Color.MAGENTA)
	return pending_samples

def run_analysis(tools, pending_samples, pargs):
	if pargs.collect:
		return
	print_tools(tools)
	install_databases(tools)
	process_all_samples(pending_samples, pargs)


def merge_all_results(tools, outtable, samples=None, force=False):
	if not force and os.path.isfile(outtable):
		msg(f"Skip merging, as {outtable} exists")
		return
	msg(f"Merging all typing results", onscreen=True, color = Color.YELLOW)
	merged_df = None
	for tool in tools:
		result_path = os.path.join("types", f"{tool.name}.tsv")
		if os.path.isfile(result_path):
			df = pd.read_csv(result_path, sep="\t", dtype=str)
			if merged_df is None:
				merged_df = df
			else:
				merged_df = pd.merge(merged_df, df, on="Genome", how="outer")
	
	if merged_df is not None:
		if samples is not None:
			merged_df = merged_df[merged_df["Genome"].isin([sample.genome for sample in samples])]
		merged_df.fillna("", inplace=True)
		merged_df.to_csv(outtable, sep="\t", index=False)
		msg(f"Merged results saved to {outtable}", onscreen=True, color=Color.GREEN)

def merge_results(tools, all_samples, pargs):
	tools_to_collect = [tool for tool in tools.values() if tool.outtype != "-"]
	collect_results_for_all_tools(tools_to_collect, all_samples, pargs.threads, pargs.force)
	merge_all_results(tools_to_collect, pargs.typing_table, force=pargs.force)


def merge_metadata_to_typing_table(typing_results_name, metadata_tables_and_keys, outtable, key="BioSample"):
	if os.path.isfile(outtable):
		msg(f"{outtable} is ready, skip merging", onscreen=True, color=Color.BLUE)
		return
	msg(f"Reading {typing_results_name}", onscreen=True, color=Color.YELLOW)
	typing_results = pd.read_csv(typing_results_name, sep="\t", dtype=str).fillna("")
	for table, key in metadata_tables_and_keys:
		msg(f"Merging {table} to result", onscreen=True, color=Color.GREEN)
		additional_df = pd.read_csv(table, sep="\t", dtype=str).fillna("")
		typing_results = typing_results.merge(additional_df, on=key, how="left").fillna("")
	
	if 'country' in typing_results.columns and 'UNRegion' not in typing_results.columns:
		typing_results['UNRegion'] = typing_results['country'].apply(lambda x: coco.convert(x, to="UNRegion") if pd.notna(x) else "")
	
	if 'Isolation source' in typing_results.columns and 'papG' in typing_results.columns:
		typing_results['UPEC'] = (typing_results['Isolation source'] == 'urine') & typing_results['papG'].str.contains('papgII', na=False)	
	
	typing_results.to_csv(outtable, sep="\t", index=False)
	msg(f"Ready with {outtable}", onscreen=True, color=Color.CYAN)

def main(args=None):
	global debug
	pargs = parse_args(args)
	debug = pargs.debug
	setup_environment()
	init_logging()
	
	tools, default_tools = initialize_tools(pargs, validate = False)
	all_samples = load_samples(pargs, default_tools)
	if not all_samples:
		return
	
	
	pending_samples = filter_pending_samples(all_samples)
	run_analysis(tools, pending_samples, pargs)
	merge_results(tools, all_samples, pargs)
	
	if pargs.species == "ecoli":
		stat_table = "Statistics/merged_stats.tsv"
		collect_results_for_tool("stats", "Statistics/*.stats.tsv", "tsv", all_samples, outtable=stat_table)
		merge_metadata_to_typing_table(pargs.typing_table, [(stat_table,"Genome",),(pargs.sample_dates_locations,"BioSample",),(pargs.sample_sources_keywords,"BioSample")], pargs.typing_table_with_metadata)
		filter_table(pargs.typing_table_with_metadata, pargs.filtered_table)
		create_prevalence_table(pargs.filtered_table, pargs.prevalence_table)


if __name__ == "__main__":
	main()
