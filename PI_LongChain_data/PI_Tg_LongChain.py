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

reaction_template = '[*:1]-[CH3:2].[*:3]-[CH3:4]>>[*:1]-[*:3].'
rxn = AllChem.ReactionFromSmarts(reaction_template)


df_PI = pd.read_csv('PI_Tg.csv')


initial_products = df_PI['smiles'].tolist()
tg_values = df_PI['Tg'].tolist()

# 初始化存储正常反应和异常反应的列表
final_products = []
exception_smiles = []
regular_smiles=[]


for smi, tg in zip(initial_products, tg_values):

    mol_initial_product = Chem.MolFromSmiles(smi)
    

    first_smiles_product=get_rxnsmiles(rxn, mol_initial_product, mol_initial_product)
    if len(first_smiles_product) != 4:
        exception_smiles.append({'smiles': smi, 'Tg': tg})
    else:
        success = True
        smiles_after_product=first_smiles_product[1]
        mol_after_product = Chem.MolFromSmiles(smiles_after_product)

        for _ in range(8):
            if mol_after_product:
                try:
                    smiles_product = get_rxnsmiles(rxn, mol_after_product, mol_initial_product)
                    smiles_product_select=smiles_product[1]
                    mol_after_product = Chem.MolFromSmiles(smiles_product_select)
                except:
                    success = False
                    break
            else:
                success = False
                break

        if success:
            regular_smiles.append({'smiles': smi, 'Tg': tg})
            final_products.append({'smiles': smiles_product_select, 'Tg': tg})

df_final_products = pd.DataFrame(final_products)
df_exception_smiles = pd.DataFrame(exception_smiles)
df_regular_smiles= pd.DataFrame(regular_smiles)

# 将结果保存到不同的 CSV 文件中
df_final_products.to_csv('PI_Tg_LongChain_data.csv', index=False)
df_exception_smiles.to_csv('PI_Tg_exception_smiles.csv', index=False)
df_regular_smiles.to_csv('PI_Tg_regular_smiles.csv', index=False)

print("已完成")
