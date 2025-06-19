import os

# Function to rename folders
def rename_folders(path, path2):
    # List all items in the specified directory
    folders = os.listdir(path)
    for folder in folders:
        # Check if the folder name is a number and can be converted to float
        try:
            num = float(folder)
            # Multiply by 1000 to get the new name
            new_name = str(int(round(num * 100)))
            # Construct full old and new paths
            old_path = os.path.join(path, folder)
            new_path = os.path.join(path2, new_name)
            # Rename the folder
            os.rename(old_path, new_path)
            print(f"Renamed '{old_path}' to '{new_path}'")
        except ValueError:
            # Skip if the folder name is not a number
            print(f"Skipping non-numeric folder name: {folder}")

# Create the 'done' folder if it doesn't exist
def create_done_folder(path):
    if not os.path.exists(path):
        os.makedirs(path)
        print(f"Created folder: {path}")
    else:
        print(f"Folder already exists: {path}")

# Move contents of 'done' folder to '../done'
def move_done_contents(src_path, dst_path):
    if os.path.exists(src_path):
        for item in os.listdir(src_path):
            src_item = os.path.join(src_path, item)
            dst_item = os.path.join(dst_path, item)
            if os.path.isfile(src_item):
                os.rename(src_item, dst_item)
            elif os.path.isdir(src_item):
                os.rename(src_item, dst_item)
        print(f"Moved contents from '{src_path}' to '{dst_path}'")
    else:
        print(f"Source folder does not exist: {src_path}")

# Specify the paths
directory_path = '.'
directory_path2 = 'done'

# Create the destination directory if it does not exist
if not os.path.exists(directory_path2):
    os.makedirs(directory_path2)

# Call the functions
rename_folders(directory_path, directory_path2)
create_done_folder(directory_path2)
move_done_contents(directory_path2, directory_path)
