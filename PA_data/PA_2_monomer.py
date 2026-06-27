import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
import os

# 反应模板：将聚酰胺反应分解为二胺和二酸
reaction_template = '[C:1](=[O:2])[NH:3]>>[C:1](=[O:2])[OH].[N:3]'
rxn = AllChem.ReactionFromSmarts(reaction_template)

def get_rxnsmiles(rxn_1, old_mol1): 
    new_smis_1 = []  # 存储第一个生成的分子（通常是二酸）
    new_smis_2 = []  # 存储第二个生成的分子（通常是二胺）
    
    # 用try语句防止错误中断
    try:
        ps = rxn_1.RunReactants([old_mol1])  # 运行反应，得到反应产物
        
        # 遍历反应产物
        for p in ps: 
            smi_1 = Chem.MolToSmiles(p[0])  # 第一个生成的分子（通常是二酸）
            new_smis_1.append(smi_1)        # 将第一个分子加入 new_smis_1
            
            if len(p) > 1:  # 如果有第二个分子（通常是二胺）
                smi_2 = Chem.MolToSmiles(p[1])  # 第二个生成的分子（通常是二胺）
                new_smis_2.append(smi_2)        # 将第二个分子加入 new_smis_2
            
    except Exception as e:
        print(f"Error during reaction: {e}")
        return "", ""  # 如果有错误，返回空的两个列表
    
    return new_smis_1, new_smis_2  # 返回两个列表


# 读取聚酰胺SMILES文件
input_file = 'PA_SMILES.csv'  # 你的输入文件路径
output_file_normal = 'normal_results.csv'
output_file_exception = 'exception_results.csv'

df = pd.read_csv(input_file)  # 假设文件中有 "smiles" 列存储聚酰胺的SMILES

# 存储结果
normal_results = []
exception_results = []

# 遍历每个聚酰胺的SMILES
for idx, row in df.iterrows():
    polyamide_smi = row['smiles']
    mol = Chem.MolFromSmiles(polyamide_smi)
    
    if mol is None:
        exception_results.append([polyamide_smi, "", ""])  # 无法解析的SMILES存入异常文件
        continue
    
    # 获取二胺和二酸
    acids, diamines = get_rxnsmiles(rxn, mol)

    if len(acids) == 1 and len(diamines) == 1:
        # 如果反应生成了一个二酸和一个二胺，则是正常结果
        normal_results.append([polyamide_smi, acids[0], diamines[0]])
    else:
        # 如果生成的分子数量不对，存入异常结果
        exception_results.append([polyamide_smi, "", ""])

# 保存正常结果和异常结果
normal_df = pd.DataFrame(normal_results, columns=["Polyamide_SMILES", "Diacid_SMILES", "Diamine_SMILES"])
exception_df = pd.DataFrame(exception_results, columns=["Polyamide_SMILES", "Diacid_SMILES", "Diamine_SMILES"])

normal_df.to_csv(output_file_normal, index=False)
exception_df.to_csv(output_file_exception, index=False)

print(f"Normal results saved to {output_file_normal}")
print(f"Exception results saved to {output_file_exception}")
