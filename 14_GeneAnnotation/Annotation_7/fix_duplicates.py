import sys
from collections import defaultdict

# --- 配置 ---
input_file = "Paragonimus_proliferus_sort2.gff3"  # 你的有问题的文件
output_file = "Paragonimus_proliferus_sort3.gff3" # 修复后的文件

def get_id(attr_str):
    """从属性字符串中提取 ID"""
    for item in attr_str.split(';'):
        if item.startswith('ID='):
            return item.split('=')[1]
    return None

def process_gff(in_f, out_f):
    # 1. 第一遍扫描：收集所有 gene 的坐标信息
    gene_coords = defaultdict(list) # ID -> [(chrom, start, end, strand, other_cols...)]
    
    print("Step 1: Scanning gene coordinates...")
    with open(in_f, 'r') as f:
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            
            if parts[2] == 'gene':
                gid = get_id(parts[8])
                if gid:
                    gene_coords[gid].append({
                        'chrom': parts[0],
                        'source': parts[1],
                        'start': int(parts[3]),
                        'end': int(parts[4]),
                        'score': parts[5],
                        'strand': parts[6],
                        'phase': parts[7],
                        'attr': parts[8]
                    })

    # 2. 计算合并后的 gene 坐标
    merged_genes = {}
    for gid, records in gene_coords.items():
        # 假设同一基因的染色体和链是一致的，直接取第一个
        chrom = records[0]['chrom']
        strand = records[0]['strand']
        
        # 核心：取最小 start 和最大 end
        min_start = min(r['start'] for r in records)
        max_end = max(r['end'] for r in records)
        
        merged_genes[gid] = {
            'chrom': chrom,
            'source': records[0]['source'], # 沿用第一个
            'start': min_start,
            'end': max_end,
            'score': '.',
            'strand': strand,
            'phase': '.',
            'attr': records[0]['attr'] # 沿用第一个的属性 (ID=...;Name=...)
        }

    print(f"Step 2: Merged {sum(len(v) for v in gene_coords.values())} gene lines into {len(merged_genes)} unique genes.")

    # 3. 第二遍扫描：写入文件 (替换 gene 行)
    # 为了保持原来的顺序，我们还是逐行读，
    # 遇到 gene 行时，检查是否已经写过这个 ID，如果没写过，就写那个合并后的版本
    # 如果写过了，就跳过（去重）
    
    written_genes = set()
    
    print("Step 3: Writing output...")
    with open(in_f, 'r') as fin, open(out_f, 'w') as fout:
        for line in fin:
            if line.startswith('#'):
                fout.write(line)
                continue
            
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            
            if parts[2] == 'gene':
                gid = get_id(parts[8])
                if gid and gid not in written_genes:
                    # 写入合并后的 gene 行
                    info = merged_genes[gid]
                    new_line = "\t".join([
                        info['chrom'], info['source'], 'gene',
                        str(info['start']), str(info['end']),
                        info['score'], info['strand'], info['phase'],
                        info['attr']
                    ])
                    fout.write(new_line + "\n")
                    written_genes.add(gid)
                else:
                    # 已经写过这个基因了，跳过这一行（这就是去重！）
                    continue
            else:
                # 其他行 (mRNA, exon...) 直接照抄
                fout.write(line)

    print("Done!")

if __name__ == "__main__":
    process_gff(input_file, output_file)