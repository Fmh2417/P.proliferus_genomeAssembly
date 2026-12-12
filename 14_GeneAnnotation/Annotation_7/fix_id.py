import sys
import re

# --- 配置 ---
input_gff = "Paragonimus_proliferus_sort3.gff3"
output_gff = "Paragonimus_proliferus.gff3"

print(f"Reading {input_gff} ...")

count_fixed = 0

with open(input_gff, 'r') as fin, open(output_gff, 'w') as fout:
    for line in fin:
        if line.startswith("#"):
            fout.write(line)
            continue
            
        parts = line.strip().split('\t')
        if len(parts) < 9: 
            fout.write(line)
            continue
            
        feature_type = parts[2]
        attr_str = parts[8]
        
        # 只需要处理子特征 (exon, CDS, UTR)
        if feature_type not in ['gene', 'mRNA']:
            
            # 解析属性
            attrs = {}
            # 保持属性的原始顺序列表，以便重建
            attr_order = []
            
            for item in attr_str.split(';'):
                if '=' in item:
                    k, v = item.split('=', 1)
                    k = k.strip()
                    attrs[k] = v.strip()
                    attr_order.append(k)
            
            curr_id = attrs.get('ID', '')
            parent_id = attrs.get('Parent', '')
            
            # 核心逻辑：如果 ID 看起来像旧格式 (evm.model...) 且 Parent 是新格式
            if 'evm.model' in curr_id and parent_id:
                # 尝试提取后缀 (比如 .exon1 或 .cds.1)
                # 正则匹配：找到 evm.model.Chr_X.X 之后的部分
                # 或者更简单：直接找到 Parent 对应的后缀
                
                # 假设旧 ID 是 evm.model.Chr_1.1.exon1
                # 我们很难知道 evm.model.Chr_1.1 对应哪个 PPRO (除非建立映射)
                # 但！既然 Parent 已经是 PPRO_00001.t1 了
                # 我们只需要保留后缀 (.exon1) 并拼接到 Parent 后面即可！
                
                # 提取后缀：从最后一个点开始，或者匹配 exon/cds
                # 比如 .exon1, .cds.1
                
                match = re.search(r'\.(exon\d+|cds\.*\d+|utr\d*)$', curr_id, re.IGNORECASE)
                if match:
                    suffix = match.group(0) # .exon1
                    new_id = parent_id + suffix
                    
                    attrs['ID'] = new_id
                    count_fixed += 1
                else:
                    # 如果正则没匹配到标准后缀，尝试硬替换
                    # 比如把 evm.model.Chr_1.1 替换成 Parent ID
                    # 这比较冒险，因为不知道旧ID里哪部分是基名
                    # 方案 B: 直接用 Parent + 特征类型 + 坐标 生成一个唯一 ID
                    # PPRO_00001.t1.exon.25359
                    new_id = f"{parent_id}.{feature_type}.{parts[3]}"
                    attrs['ID'] = new_id
                    count_fixed += 1

            # 重建属性字符串
            new_attr_list = []
            # 强制 ID 和 Parent 在前
            if 'ID' in attrs: new_attr_list.append(f"ID={attrs['ID']}")
            if 'Parent' in attrs: new_attr_list.append(f"Parent={attrs['Parent']}")
            
            for k in attr_order:
                if k not in ['ID', 'Parent']:
                    new_attr_list.append(f"{k}={attrs[k]}")
            
            parts[8] = ';'.join(new_attr_list)
            fout.write('\t'.join(parts) + '\n')
            
        else:
            # gene 和 mRNA 直接写回
            fout.write(line)

print(f"Done! Fixed IDs for {count_fixed} sub-features.")
print(f"Output saved to: {output_gff}")