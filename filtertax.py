import os

def process_file(file_path):
    with open(file_path, 'r') as file:
        lines = file.readlines()
    
    with open(file_path, 'w') as file:
        for line in lines:
            parts = line.strip().split('\t')
            if len(parts) >= 6:
                # Keep only the last taxonomic level
                parts[1] = parts[1].split(';')[-1]
                parts[3] = parts[3].split(';')[-1]
            file.write('\t'.join(parts) + '\n')

# Process all .dist files in the current directory
for filename in os.listdir('.'):
    if filename.endswith('.dist'):
        print(f"Processing {filename}...")
        process_file(filename)

print("Processing complete. All .dist files have been updated.")
