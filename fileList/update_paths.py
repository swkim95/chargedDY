#!/usr/bin/env python

import os
import glob

def update_file_paths(file_path):
    """Update file paths in the given text file by adding the dcap prefix."""
    with open(file_path, 'r') as f:
        content = f.read()
    
    # Replace paths that start with /pnfs/ with the dcap prefix
    # updated_content = content.replace('/pnfs/', 'dcap://cluster142.knu.ac.kr//pnfs/')
    # Replace paths that start with dcap prefix with the xroot prefix
    # updated_content = content.replace('dcap://cluster142.knu.ac.kr//pnfs/knu.ac.kr/data/cms/', 'root://cluster142.knu.ac.kr//')
    # Replace paths that start with xroot prefix with the dcap prefix
    updated_content = content.replace('/pnfs/knu.ac.kr/data/cms/', '\tdcap://cluster142.knu.ac.kr//pnfs/knu.ac.kr/data/cms/')
    # Replace paths that start with dcap prefix with the dcap prefix with tab in front of the path
    # updated_content = content.replace('dcap', '\tdcap')
    
    # Write the updated content back to the file
    with open(file_path, 'w') as f:
        f.write(updated_content)
    
    return '/pnfs/knu.ac.kr/data/cms/' in content  # Return True if file was modified

def main():
    # Root directory
    root_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Find all text files recursively
    txt_files = []
    for year in ['2016', '2016APV', '2017', '2018']:
        year_dir = os.path.join(root_dir, year)
        if not os.path.isdir(year_dir):
            continue
            
        # Find all txt files in this year's directory structure
        for dirpath, _, filenames in os.walk(year_dir):
            for filename in filenames:
                if filename.endswith('.txt'):
                    txt_files.append(os.path.join(dirpath, filename))
    
    # Process each text file
    modified_count = 0
    for txt_file in txt_files:
        if update_file_paths(txt_file):
            modified_count += 1
            print("Updated: %s" % txt_file)
    
    print("Total files processed: %d" % len(txt_files))
    print("Files modified: %d" % modified_count)

if __name__ == "__main__":
    main() 