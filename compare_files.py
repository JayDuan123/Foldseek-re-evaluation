import os

def load_data_as_set(filepath):
   
    expanded_path = os.path.expanduser(filepath)
    try:
        with open(expanded_path, 'r') as file:
            
            all_data = file.read().split()
            
            return set(all_data)
    except FileNotFoundError:
        print(f"错误：文件未找到 '{expanded_path}'")
        return None
file_40 = '~/Jay/scop_sf_represeq_lib_latest.40clust'
file_95 = '~/Jay/scop_sf_represeq_lib_latest.95clust'
set_40 = load_data_as_set(file_40)
set_95 = load_data_as_set(file_95)

if set_40 is not None and set_95 is not None:
    unique_to_40 = set_40 - set_95
    unique_to_95 = set_95 - set_40
    common_items = set_40 & set_95
    print(f"\n在 {os.path.basename(file_40)} 中独有的数据共有 {len(unique_to_40)} 个。")

    print(f"\n在 {os.path.basename(file_95)} 中独有的数据共有 {len(unique_to_95)} 个。")
    
    print(f"\n两个文件共有的数据共有 {len(common_items)} 个。")
