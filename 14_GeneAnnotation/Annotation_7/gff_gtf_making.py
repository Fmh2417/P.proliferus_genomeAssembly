import sys

# --- 配置文件路径 ---
mapping_file = "anno_info.txt" 
old_gff = "genome.gff3"
new_gff = "Paragonimus_proliferus_init.gff3"

# 1. 加载白名单和构建 ID 映射
id_map = {}      
anno_map = {}    
valid_model_ids = set() # 存 mRNA ID (evm.model...)
valid_tu_ids = set()    # 存 Gene ID (evm.TU...)

print("正在加载映射文件...")
with open(mapping_file, 'r') as f:
    header = next(f) # 跳过表头
    for line in f:
        parts = line.strip().split('\t')
        if len(parts) >= 5:
            model_id = parts[0]   # 旧 mRNA ID (evm.model.Chr_1.1)
            new_id = parts[4]     # 新 Gene ID Base (PPRO_00001)
            anno = parts[2]
            
            # 存入映射: model -> new_id
            id_map[model_id] = new_id
            anno_map[model_id] = anno
            valid_model_ids.add(model_id)
            
            # 推导 gene ID (TU)
            # 假设规则: 将 .model. 替换为 .TU.
            tu_id = model_id.replace("model", "TU") 
            valid_tu_ids.add(tu_id)
            
            # 存入映射: TU -> new_id
            id_map[tu_id] = new_id 

print(f"白名单加载完成。有效 mRNA: {len(valid_model_ids)}, 有效 Gene: {len(valid_tu_ids)}")

# 2. 处理 GFF3 文件
print("正在处理 GFF3...")
with open(old_gff, 'r') as fin, open(new_gff, 'w') as fout:
    count_kept = 0
    for line in fin:
        # 保留注释行
        if line.startswith('#'):
            fout.write(line)
            continue
        
        cols = line.strip().split('\t')
        if len(cols) < 9: continue
        
        # 解析属性列
        attr_str = cols[8]
        attrs = {}
        for item in attr_str.split(';'):
            if '=' in item:
                k, v = item.split('=', 1)
                attrs[k] = v.strip()
        
        curr_id = attrs.get('ID', '')
        curr_parent = attrs.get('Parent', '')
        
        keep = False
        new_base_id = "" # 这是 PPRO_00001 这种基础 ID

        # --- 判定逻辑: 是否保留该行 ---
        
        # A. 如果是 gene (TU)
        if cols[2] == 'gene':
            if curr_id in valid_tu_ids:
                keep = True
                new_base_id = id_map[curr_id]
                
        # B. 如果是 mRNA (Model)
        elif cols[2] == 'mRNA':
            if curr_id in valid_model_ids:
                keep = True
                new_base_id = id_map[curr_id]
                
        # C. 如果是子特征 (exon, CDS, UTR)
        else:
            # 它的 Parent 应该是 mRNA ID (evm.model...)
            if curr_parent in valid_model_ids:
                keep = True
                new_base_id = id_map[curr_parent]

        # --- 只有保留的行才进行 ID 替换 ---
        if keep:
            # 1. 设置 ID 和 Parent
            # ------------------------------------------------
            # 情况 A: Gene
            if cols[2] == 'gene':
                attrs['ID'] = new_base_id
                attrs['Name'] = new_base_id
                # Gene 通常没有 Parent，如果原文件有且不是指向 gene 的话，可能需要特殊处理
                # 这里假设 gene 是顶级特征，不需要 Parent

            # 情况 B: mRNA
            elif cols[2] == 'mRNA':
                # mRNA ID 必须加后缀 .t1，避免与 Gene ID 冲突！
                attrs['ID'] = new_base_id + ".t1"
                # mRNA 的 Parent 是 Gene (PPRO_00001)
                attrs['Parent'] = new_base_id
                attrs['Name'] = new_base_id + ".t1"
                
                # 更新 Note 信息
                if curr_id in anno_map:
                     attrs['Note'] = anno_map[curr_id].replace(' ', '_')

            # 情况 C: 子特征 (Exon/CDS)
            else:
                # 子特征的 ID 可以保留原样，或者也更新 (这里保留原样，省事)
                # 关键是 Parent！Parent 必须指向 mRNA 的新 ID (.t1)
                attrs['Parent'] = new_base_id + ".t1"
            
            # ------------------------------------------------

            # 2. 重组属性字符串 (确保 ID 和 Parent 在前)
            new_attr_list = []
            if 'ID' in attrs: 
                new_attr_list.append(f"ID={attrs['ID']}")
            if 'Parent' in attrs: 
                new_attr_list.append(f"Parent={attrs['Parent']}")
            
            # 添加其他属性
            for k, v in attrs.items():
                if k not in ['ID', 'Parent']:
                    new_attr_list.append(f"{k}={v}")
            
            cols[8] = ';'.join(new_attr_list)
            fout.write('\t'.join(cols) + '\n')
            
            if cols[2] == 'mRNA': 
                count_kept += 1

print(f"处理完成！成功转换并保留了 {count_kept} 个基因模型。")