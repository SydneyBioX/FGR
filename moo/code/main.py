import scanpy as sc
import numpy as np
import json, os, subprocess
import argparse

parser = argparse.ArgumentParser(description="Process")
parser.add_argument("--training_dataset_path", type=str)
parser.add_argument("--validate_dataset_path", type=str)
parser.add_argument("--panel_num", type=int, help="Number of proteins in panel", default=4)
parser.add_argument("--search_space_path", type=str, help="Path of searching protein set")
parser.add_argument("--n_objs", type=int, help="Number of objectives",default=3)
parser.add_argument("--granularity", type=int, help="Granularity of reference directions in MOO",default=3)    

args = parser.parse_args()

panel_num = args.panel_num
train_dataset_path = args.training_dataset_path
search_space_path= args.search_space_path
n_objs=args.n_objs
granularity=args.granularity
panel_contains_path='panel_contains'
panel_score_path='panel_score'
os.makedirs(panel_contains_path, exist_ok=True)
os.makedirs(panel_score_path, exist_ok=True)

with open(search_space_path,'r') as f:
    all_genes=json.load(f)  
    print(len(all_genes))  
search_space = {}
for i in range(panel_num):
    search_space[str(i+1)]=all_genes

trial_command = 'Rscript'
script_path = 'step.R'
max_trial_number = 1000
trial_concurrency = 10

from evo import *
evo_a=Evolution(panel_score_path, optimize_mode='maximize', population_size=15, n_objs=n_objs, granularity=granularity)
evo_a.update_search_space(search_space)

for i in range(max_trial_number // trial_concurrency):
    para_id_list=list(range(i*trial_concurrency+1,(i+1)*trial_concurrency+1))
    current_panels=evo_a.generate_multiple_panels(para_id_list)
    processes=[]
    for j in para_id_list:
        with open(os.path.join(panel_contains_path, str(j)+'.json'),'w') as f:
            json.dump(current_panels[j%trial_concurrency-1], f)
        
        panel_txt_path=os.path.join(panel_contains_path, str(j)+'.txt')
        with open(panel_txt_path, "w") as file:
            for gene_name in list(current_panels[j%trial_concurrency-1].values()):
                file.write(gene_name + "\n")
                
        cur_final_score_path=os.path.join(panel_score_path, str(j)+'_scores.csv')
        process = subprocess.Popen([trial_command, script_path, train_dataset_path, panel_txt_path, cur_final_score_path])
        processes.append(process)
    for process in processes:
        process.wait()
    for j in para_id_list:
        sucess_ornot, reward =evo_a.receive_trial_result(j)
        with open(os.path.join(panel_contains_path, str(j)),'w') as f:
            f.write(str(reward))
        evo_a.trial_end(j, sucess_ornot)


final_population = []
for indiv in evo_a.population:
    final_population.append({
        "config": indiv.config,
        "result": indiv.result  # this should be a dict with all objective values
    })
with open("final_population.json", 'w') as f6:
    json.dump(final_population, f6, indent=2)        