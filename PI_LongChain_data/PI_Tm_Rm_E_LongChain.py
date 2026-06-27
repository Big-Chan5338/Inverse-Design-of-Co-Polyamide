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

def get_rxnsmiles_1(rxn, old_mol1):
    new_smis = []
    try:
        ps = rxn.RunReactants((old_mol1,))
        for p in ps:
            smi = Chem.MolToSmiles(p[0])
            new_smis.append(smi)
    except:
        pass  # 可以根据具体情况处理异常，这里简单忽略
    
    return new_smis

reaction_template = '[*:1]-[I:2].[*:3]-[I:4]>>[*:1]-[*:3].'
rxn = AllChem.ReactionFromSmarts(reaction_template)

reaction_template_1 = '[I:1]>>[C:1]'
rxn_1 = AllChem.ReactionFromSmarts(reaction_template_1)


df_PI = pd.read_csv('PI_E.csv')


initial_products = df_PI['smiles'].tolist()
tm_values = df_PI['E'].tolist()

# 初始化存储正常反应和异常反应的列表
final_products = []
exception_smiles = []
regular_smiles=[]


for smi, tm in zip(initial_products, tm_values):

    modified_smiles = smi.replace('*', 'I')
    mol_initial_product = Chem.MolFromSmiles(modified_smiles)
    

    first_smiles_product=get_rxnsmiles(rxn, mol_initial_product, mol_initial_product)
    if len(first_smiles_product) != 4:
        exception_smiles.append({'smiles': smi, 'E': tm})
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
            final_mol_0 = Chem.MolFromSmiles(smiles_product_select)
            final_smiles_0 = get_rxnsmiles_1(rxn_1, final_mol_0)[0]
            final_mol_1 = Chem.MolFromSmiles(final_smiles_0)
            final_smiles_1 = get_rxnsmiles_1(rxn_1, final_mol_1)[0]

            regular_smiles.append({'smiles': smi, 'E': tm})
            final_products.append({'smiles': final_smiles_1, 'E': tm})

df_final_products = pd.DataFrame(final_products)
df_exception_smiles = pd.DataFrame(exception_smiles)
df_regular_smiles= pd.DataFrame(regular_smiles)

# 将结果保存到不同的 CSV 文件中
df_final_products.to_csv('PI_E_LongChain_data.csv', index=False)
df_exception_smiles.to_csv('PI_E_exception_smiles.csv', index=False)
df_regular_smiles.to_csv('PI_E_regular_smiles.csv', index=False)

print("已完成")
