import sys
import re

# --- 配置输入输出 ---
input_gff = "Paragonimus_proliferus_patched.gff3"
output_gff = "Paragonimus_proliferus_sort.gff3"

def parse_chromosome(chrom_name):
    """
    解析染色体名称，用于排序。
    Chr_1 -> (1)
    Chr_10 -> (10)
    scaffold_1 -> (1000, 1) # 让 scaffold 排在 Chr 后面
    """
    match = re.search(r'Chr_(\d+)', chrom_name)
    if match:
        return (0, int(match.group(1))) # 优先级 0 (最高)
    else:
        # 其他名字，按字母序排在后面
        return (1, chrom_name)

def feature_priority(feature_type):
    """定义特征层级优先级，保证 gene 在前"""
    priority = {
        'gene': 0,
        'mRNA': 1,
        'exon': 2,
        'CDS': 3,
        'five_prime_UTR': 4,
        'three_prime_UTR': 5
    }
    return priority.get(feature_type, 99)

def sort_gff3(input_file, output_file):
    header_lines = []
    records = []

    print(f"Reading {input_file} ...")
    with open(input_file, 'r') as f:
        for line in f:
            if line.strip() == "": continue
            if line.startswith("#"):
                header_lines.append(line)
                continue
            
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            
            chrom = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            feature = parts[2]
            
            # 将每行存为一个元组，方便排序
            records.append({
                'line': line,
                'chrom': chrom,
                'start': start,
                'end': end,
                'feature': feature
            })

    print(f"Sorting {len(records)} records ...")
    
    # 核心排序逻辑
    # 1. 染色体 (Chr_1 < Chr_2)
    # 2. 起始坐标 (小 -> 大)
    # 3. 终止坐标 (大 -> 小，包含关系)
    # 4. 特征类型 (gene < mRNA < exon)
    records.sort(key=lambda x: (
        parse_chromosome(x['chrom']), 
        x['start'], 
        -x['end'], 
        feature_priority(x['feature'])
    ))

    print(f"Writing to {output_file} ...")
    with open(output_file, 'w') as out:
        # 写入 GFF3 头部
        if not any(l.startswith("##gff-version") for l in header_lines):
            out.write("##gff-version 3\n")
        
        for line in header_lines:
            # 过滤掉可能重复的 version 行
            if not line.startswith("##gff-version"):
                out.write(line)
        
        for rec in records:
            out.write(rec['line'])

    print("Done!")

if __name__ == "__main__":
    sort_gff3(input_gff, output_gff)