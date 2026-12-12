import os
import subprocess

ref_file = "P00784.txt"
ppro_file = "Paragonimus_proliferus.fa"

# 1. 读取官方下载的 P00784 序列并自检成熟肽位点
ref_id = ""
ref_lines = []
with open(ref_file) as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            ref_id = line[1:].split()[0]
        else:
            ref_lines.append(line)

full_ref_seq = "".join(ref_lines)

# 经典成熟肽起始特征序列: IPEYVDWRQK (对应 UniProt 成熟肽起点 134)
mature_start_idx = full_ref_seq.find("IPEYVDWRQK")
if mature_start_idx == -1:
    raise ValueError("未能找到木瓜蛋白酶成熟肽起始序列 IPEYVDWRQK！")

print(f">>> 找到官方 Papain 成熟肽起点，位于前体序列第 {mature_start_idx + 1} 位。")

# 国际标准成熟肽编号映射字典 (包含朋友要求的 68 位)
mature_pos_map = {
    "Cys25": 25,
    "S2_67": 67,
    "S2_68": 68,
    "S2_133": 133,
    "S2_157": 157,
    "His159": 159,
    "S2_160": 160,
    "Asn175": 175,
    "S2_205": 205
}

# 程序自检：确认参考氨基酸绝对正确
check_cys = full_ref_seq[mature_start_idx + 25 - 1]
check_his = full_ref_seq[mature_start_idx + 159 - 1]
check_asn = full_ref_seq[mature_start_idx + 175 - 1]
assert check_cys == 'C', f"催化残基 Cys25 校验失败，实际为: {check_cys}"
assert check_his == 'H', f"催化残基 His159 校验失败，实际为: {check_his}"
assert check_asn == 'N', f"催化残基 Asn175 校验失败，实际为: {check_asn}"
print(f">>> 自检通过！催化三联体 Cys25('C')、His159('H')、Asn175('N') 100% 精准锚定！")

# 2. 合并序列并运行 MAFFT
combined_fa = "ppro_with_official_p00784.fa"
with open(combined_fa, "w") as out_fa:
    out_fa.write(f">REF_Papain_P00784\n{full_ref_seq}\n")
    with open(ppro_file) as pf:
        out_fa.write(pf.read())

print(">>> 正在调用 MAFFT 运行高精度 L-INS-i 比对 (带 check=True)...")
aligned_fa = "ppro_with_official_p00784_aln.fa"
subprocess.run(f"mafft --localpair --maxiterate 1000 {combined_fa} > {aligned_fa}", shell=True, check=True)

# 3. 解析比对文件
aln_records = {}
cur_header = ""
with open(aligned_fa) as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            cur_header = line[1:].split()[0]
            aln_records[cur_header] = []
        else:
            aln_records[cur_header].append(line)

for k in aln_records:
    aln_records[k] = "".join(aln_records[k])

aln_ref = aln_records["REF_Papain_P00784"]

# 定位各个目标位点在比对对齐列中的坐标
aln_col_map = {}
ref_ungapped_counter = 0

for col_idx, char in enumerate(aln_ref):
    if char != "-":
        ref_ungapped_counter += 1
        # 判断是否落在成熟肽范围内
        if ref_ungapped_counter >= (mature_start_idx + 1):
            cur_mature_pos = ref_ungapped_counter - mature_start_idx
            for site_name, target_pos in mature_pos_map.items():
                if cur_mature_pos == target_pos:
                    aln_col_map[site_name] = col_idx

# 4. 生成规范对照表 (第一行为官方 Papain 参考标尺)
cols = ["Gene_ID", "Cys25", "His159", "Asn175", "S2_67", "S2_68", "S2_133", "S2_157", "S2_160", "S2_205"]
rows = ["\t".join(cols)]

# 提取参考行真实残基
ref_row = ["REF_Papain_P00784"] + [aln_ref[aln_col_map[s]] for s in cols[1:]]
rows.append("\t".join(ref_row))

# 遍历每一个 P. proliferus 基因
for g_id, seq in aln_records.items():
    if g_id == "REF_Papain_P00784":
        continue
    g_row = [g_id] + [seq[aln_col_map[s]] for s in cols[1:]]
    rows.append("\t".join(g_row))

with open("S2_catalytic_subsite_table_official.tsv", "w") as out:
    out.write("\n".join(rows) + "\n")

print(">>> 成功生成官方校验版对照表: S2_catalytic_subsite_table_official.tsv！")

