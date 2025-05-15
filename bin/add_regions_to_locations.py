import pandas as pd
from pandarallel import pandarallel
import country_converter as coco

# Initialize parallel processing
pandarallel.initialize(progress_bar=True, nb_workers=40)

# Load the data
input_file = "ncbi_geographic_locations_regions.tsv"
df = pd.read_csv(input_file, sep="\t", dtype=str)

# Ensure all expected columns exist
expected_cols = ['geographic_location', 'region_and_locality', 'country', 'city', 'UNRegion']
for col in expected_cols:
    if col not in df.columns:
        df[col] = ""

# Fill missing UNRegion values in parallel
def get_un_region(country, existing_region):
    if pd.notna(existing_region) and existing_region.strip():
        return existing_region
    try:
        region = coco.convert(names=country, to='UNRegion')
        if not region or region == 'not found':
            return "NA"
        return region
    except:
        return "NA"

df['UNRegion'] = df.parallel_apply(lambda row: get_un_region(row['country'], row['UNRegion']), axis=1)

# Save the result
df.to_csv(input_file, sep="\t", index=False)
