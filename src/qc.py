# %% [markdown]
# # Imports

# %%
import os
import glob
import subprocess
import pandas as pd

# %% [markdown]
# # Quality Control and Sequencing Depth Analysis

# %%
# Get all FASTQ files in the raw data directory
raw_data_dir = 'data/raw'
fastq_files = sorted(glob.glob(os.path.join(raw_data_dir, '*.fastq')))

# %%
# Create a dictionary to store sequencing depth info
depth_data = {}

for fastq_file in fastq_files:
    print(f"Processing file: {fastq_file}")
    # Use wc -l command (much faster than Python line counting)
    result = subprocess.run(['wc', '-l', fastq_file], capture_output=True, text=True)
    num_lines = int(result.stdout.split()[0])
    
    # FASTQ format has 4 lines per read
    num_reads = num_lines // 4
    
    # Extract filename
    filename = os.path.basename(fastq_file)
    depth_data[filename] = num_reads

# Create a DataFrame for better visualization
df = pd.DataFrame(list(depth_data.items()), columns=['Filename', 'Number of Reads'])
df['Sequencing Depth (M reads)'] = df['Number of Reads'] / 1e6
df = df.sort_values('Filename')

print("Sequencing Depth for All FASTQ Files:")
print("=" * 70)
print(df.to_string(index=False))
print("=" * 70)

# Summary statistics for reproducibility
reads = df['Number of Reads']
reads_min = reads.min()
reads_max = reads.max()

print(f"\nTotal reads across all files: {df['Number of Reads'].sum():,.0f}")
print(f"Average reads per file: {df['Number of Reads'].mean():,.0f}")
print(f"Median reads per file: {reads.median():,.1f}")
print(f"Std dev of reads per file: {reads.std():,.2f}")
print(f"Range of reads per file: {reads_max - reads_min:,.0f} ({reads_min:,.0f} to {reads_max:,.0f})")


# %%
# Create the output directory if it doesn't exist
output_dir = 'vis/fastqc/raw'
os.makedirs(output_dir, exist_ok=True)

# Check which files already have FastQC reports
existing_reports = set()
for item in os.listdir(output_dir):
    if item.endswith('_fastqc.html'):
        # Extract the original filename from the report directory
        original_filename = item.replace('_fastqc.html', '.fastq')
        existing_reports.add(original_filename)

# Filter to only process files without reports
files_to_process = [f for f in fastq_files if os.path.basename(f) not in existing_reports]

print("FastQC Status:")
print("=" * 70)
print(f"Total FASTQ files: {len(fastq_files)}")
print(f"Already processed: {len(existing_reports)}")
print(f"Remaining to process: {len(files_to_process)}")
print("=" * 70)

if len(files_to_process) == 0:
    print("\nAll files have already been processed!")
else:
    # Run FastQC on remaining files
    print("\nRunning FastQC on remaining FASTQ files...")
    print("=" * 70)
    
    for fastq_file in files_to_process:
        filename = os.path.basename(fastq_file)
        print(f"Processing: {filename}")
        
        cmd = f'module load fastqc && fastqc {fastq_file} -o {output_dir} --quiet'
        os.system(cmd)
        # Run FastQC with output to the specified directory
        # result = subprocess.run(
        #     ['fastqc', fastq_file, '-o', output_dir, '--quiet'],
        #     capture_output=True,
        #     text=True
        # )
        
        # if result.returncode == 0:
        #     print(f"  ✓ Successfully generated report")
        # else:
        #     print(f"  ✗ Error: {result.stderr}")
    
    print("=" * 70)
    print(f"\nAll FastQC reports have been saved to: {output_dir}")


# %%
# Get all _1.fastq files from raw data directory
raw_files_r1 = sorted(glob.glob('data/raw/*_1.fastq'))

print(f"Found {len(raw_files_r1)} paired-end samples to process")
print("=" * 70)

for r1_file in raw_files_r1:
    # Extract sample name (e.g., SRR10354732 from SRR10354732_1.fastq)
    base_name = os.path.basename(r1_file).replace('_1.fastq', '')
    
    # Construct file paths
    r2_file = f'data/raw/{base_name}_2.fastq'
    output_r1_paired = f'data/processed/{base_name}_1_paired.fastq'
    output_r1_unpaired = f'data/processed/{base_name}_1_unpaired.fastq'
    output_r2_paired = f'data/processed/{base_name}_2_paired.fastq'
    output_r2_unpaired = f'data/processed/{base_name}_2_unpaired.fastq'
    
    # Check if output files already exist
    if os.path.exists(output_r1_paired) and os.path.exists(output_r2_paired):
        print(f"✓ {base_name}: Already processed, skipping...")
        continue
    
    print(f"Processing: {base_name}")
    
    # Build the command as a string and execute it with os.system
    cmd = f"module load trimmomatic && java -jar $TRIMMOMATIC/trimmomatic-0.39.jar PE {r1_file} {r2_file} {output_r1_paired} {output_r1_unpaired} {output_r2_paired} {output_r2_unpaired} LEADING:3 TRAILING:3"
    os.system(cmd)
    
    print(f"✓ {base_name}: Complete")
    print("-" * 70)

print("=" * 70)
print("All samples processed!")

# %%
trimmed_data_dir = 'data/processed'
fastq_files = sorted(glob.glob(os.path.join(trimmed_data_dir, '*_paired.fastq')))

# Create the output directory if it doesn't exist
output_dir = 'vis/fastqc/trimmed'
os.makedirs(output_dir, exist_ok=True)

# Check which files already have FastQC reports
existing_reports = set()
for item in os.listdir(output_dir):
    if item.endswith('_fastqc.html'):
        # Extract the original filename from the report directory
        original_filename = item.replace('_fastqc.html', '.fastq')
        existing_reports.add(original_filename)

# Filter to only process files without reports
files_to_process = [f for f in fastq_files if os.path.basename(f) not in existing_reports]

print("FastQC Status:")
print("=" * 70)
print(f"Total FASTQ files: {len(fastq_files)}")
print(f"Already processed: {len(existing_reports)}")
print(f"Remaining to process: {len(files_to_process)}")
print("=" * 70)

if len(files_to_process) == 0:
    print("\nAll files have already been processed!")
else:
    # Run FastQC on remaining files
    print("\nRunning FastQC on remaining FASTQ files...")
    print("=" * 70)
    
    for fastq_file in files_to_process:
        filename = os.path.basename(fastq_file)
        print(f"Processing: {filename}")
        
        cmd = f'module load fastqc && fastqc {fastq_file} -o {output_dir} --quiet'
        os.system(cmd)
        # Run FastQC with output to the specified directory
        # result = subprocess.run(
        #     ['fastqc', fastq_file, '-o', output_dir, '--quiet'],
        #     capture_output=True,
        #     text=True
        # )
        
        # if result.returncode == 0:
        #     print(f"  ✓ Successfully generated report")
        # else:
        #     print(f"  ✗ Error: {result.stderr}")
    
    print("=" * 70)
    print(f"\nAll FastQC reports have been saved to: {output_dir}")


