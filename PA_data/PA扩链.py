from rdkit import Chem
from rdkit.Chem import AllChem
import pandas as pd

def get_rxnsmiles(rxn, old_mol1, old_mol2):
    new_smis = []
    try:
        ps = rxn.RunReactants((old_mol1, old_mol2))
        for p in ps:
            smi = Chem.MolToSmiles(p[0])
            new_smis.append(smi)
    except:
        pass  # 可以根据具体情况处理异常，这里简单忽略
    
    return new_smis

# 定义反应模板
reaction_template = '[C:1][O&H1].[N&H2:2]>>[C:1][N*H1:2]'
rxn = AllChem.ReactionFromSmarts(reaction_template)

# 读取已经反应过一次后的产物结构数据
df_products = pd.read_csv('PA_tensilestrength_clean_data.csv')

# 获取第一次反应后的产物SMILES和Tg列
initial_products = df_products['smiles'].tolist()
tg_values = df_products['tensilestrength'].tolist()

# 初始化存储正常反应和异常反应的列表
final_products = []
exception_products = []

# 遍历每个产物结构
for smi, tg in zip(initial_products, tg_values):
    mol_initial_product = Chem.MolFromSmiles(smi)
    mol_after_product = mol_initial_product
    success = True
    
  
    for _ in range(9):
        if mol_after_product:
            try:
                mol_product = get_rxnsmiles(rxn, mol_after_product, mol_initial_product)[0]
                mol_after_product = Chem.MolFromSmiles(mol_product)
            except:
                success = False
                break
        else:
            success = False
            break
    
    # 根据反应是否成功将结果存储到相应列表
    if success:
        final_products.append({'smiles': mol_product, 'tensilestrength': tg})
    else:
        exception_products.append({'smiles': smi, 'tensilestrength': tg})

# 创建 DataFrame 存储正常反应的结果
df_final_products = pd.DataFrame(final_products)

# 创建 DataFrame 存储异常反应的结果
df_exception_products = pd.DataFrame(exception_products)

# 将结果保存到不同的 CSV 文件中
df_final_products.to_csv('final_products.csv', index=False)
df_exception_products.to_csv('exception_products.csv', index=False)

print("正常反应的 SMILES 和 Tg 值已保存到 'final_products.csv' 中.")
print("异常反应的 SMILES 和 Tg 值已保存到 'exception_products.csv' 中.")





