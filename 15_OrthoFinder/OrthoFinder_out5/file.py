import os
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from collections import defaultdict

# --- 配置 ---
input_dir = "02_trimal"  # 你的修剪后比对文件目录
output_phy = "supergene.phy"
output_fas = "supergene.fas"
partition_file = "partitions.txt" # 记录每个基因的位置(IQ-TREE用)

# 1. 读取所有比对文件
print("Reading alignment files...")
files = [f for f in os.listdir(input_dir) if f.endswith(".aln") or f.endswith(".fa")]
files.sort()

if not files:
    print(f"Error: No alignment files found in {input_dir}")
    exit(1)

# 2. 获取所有物种名 (扫描第一个文件)
species_set = set()
first_aln = list(SeqIO.parse(os.path.join(input_dir, files[0]), "fasta"))
for record in first_aln:
    species_set.add(record.id)
species_list = sorted(list(species_set))
print(f"Found {len(species_list)} species: {species_list}")

# 3. 串联序列
concatenated_seqs = defaultdict(str)
partitions = []
current_pos = 1

for f in files:
    path = os.path.join(input_dir, f)
    gene_name = os.path.splitext(f)[0]
    
    # 读取当前基因的比对
    records = {rec.id: str(rec.seq) for rec in SeqIO.parse(path, "fasta")}
    
    # 获取当前基因的长度
    gene_len = len(list(records.values())[0])
    
    # 记录分区信息 (ModelFinder 用)
    partitions.append(f"DNA, {gene_name} = {current_pos}-{current_pos + gene_len - 1}")
    current_pos += gene_len
    
    # 拼接到总序列 (如果某个物种缺失该基因，用 - 填充，虽然 SCO 不应该缺失)
    for sp in species_list:
        if sp in records:
            concatenated_seqs[sp] += records[sp]
        else:
            concatenated_seqs[sp] += "-" * gene_len # 缺失填充

# 4. 输出 FASTA 格式
print(f"Writing concatenated FASTA to {output_fas}...")
with open(output_fas, "w") as out_f:
    for sp in species_list:
        out_f.write(f">{sp}\n{concatenated_seqs[sp]}\n")

# 5. 输出 Phylip 格式 (Relaxed Phylip for PAML)
print(f"Writing concatenated Phylip to {output_phy}...")
num_taxa = len(species_list)
num_chars = len(concatenated_seqs[species_list[0]])

with open(output_phy, "w") as out_p:
    out_p.write(f"{num_taxa} {num_chars}\n")
    for sp in species_list:
        # PAML 要求名字和序列之间有空格，名字最好不要太长
        # 这里输出 Relaxed Phylip
        out_p.write(f"{sp}  {concatenated_seqs[sp]}\n")

# 6. 输出分区文件
with open(partition_file, "w") as out_part:
    out_part.write("\n".join(partitions))

print("Done! Files generated.")

