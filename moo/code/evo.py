import copy
import os
import random
import numpy as np
import pandas as pd
from collections import deque
from itertools import combinations
from sklearn.preprocessing import normalize
import json

class Gene_panel:
    
    def __init__(self, config=None, info=None, result=None):
        self.config = config
        self.result = result
    def __str__(self):
        return "config :" + str(self.config) + ", result: " + str(self.result)


def random_config_generator(search_space, is_rand, random_state, old_config=None):
    
    if old_config:
        new_config=copy.deepcopy(old_config)
    else:
        new_config={item:None for item in search_space}  
    for item in is_rand:
        if is_rand[item]:
            _index = random_state.randint(len(search_space[item]))
            new_config[item] = search_space[item][_index]
    return new_config


def generate_reference_directions(M, p):
   
    def recursive_dirs(m, total, prefix, dirs):
        if m == 1:
            dirs.append(prefix + [total])
        else:
            for i in range(total + 1):
                recursive_dirs(m - 1, total - i, prefix + [i], dirs)
    dirs = []
    recursive_dirs(M, p, [], dirs)
    dirs = np.array(dirs) / p
    return normalize(dirs, norm='l2')


def dominates(indiv1, indiv2):
    better_or_equal = all(indiv1.result[obj] >= indiv2.result[obj] for obj in indiv1.result)
    strictly_better = any(indiv1.result[obj] > indiv2.result[obj] for obj in indiv1.result)
    return better_or_equal and strictly_better


def fast_non_dominated_sort(population):
    fronts = [[]]
    domination_counts = {}
    dominated_solutions = {}

    for i, p in enumerate(population):
        dominated_solutions[i] = []
        domination_counts[i] = 0
        for j, q in enumerate(population):
            if dominates(p, q):
                dominated_solutions[i].append(j)
            elif dominates(q, p):
                domination_counts[i] += 1
        if domination_counts[i] == 0:
            fronts[0].append(i)

    i = 0
    while len(fronts[i]) > 0:
        next_front = []
        for p_idx in fronts[i]:
            for q_idx in dominated_solutions[p_idx]:
                domination_counts[q_idx] -= 1
                if domination_counts[q_idx] == 0:
                    next_front.append(q_idx)
        i += 1
        fronts.append(next_front)
    return fronts[:-1]


def associate_to_reference(population, directions, objective_list):
    normalized_objs = []
    for indiv in population:
        obj_vector = np.array([indiv.result[obj] for obj in objective_list])
        normalized_objs.append(obj_vector)
    normalized_objs = normalize(normalized_objs, axis=1)

    associations = []
    for vec in normalized_objs:
        print(directions)
        print(vec)
        similarities = np.dot(directions, vec)
        best_dir = np.argmax(similarities)
        associations.append(best_dir)
    return associations
 

class Evolution:
    

    def __init__(self, panel_score_path, optimize_mode='maximize', population_size=32, n_objs=3, granularity=4):
        self.panel_score_path = panel_score_path
        self.optimize_mode = optimize_mode
        self.population_size = population_size

        self.running_trials = {}
        self.num_running_trials = 0
        self.random_state = None
        self.population = None
        self.space = None
        self.unsatisfied = 0
        self.param_ids = deque()
        
        self.n_objs = n_objs
        self.granularity = granularity
        self.objective_list = []  # dynamically assigned
        self.reference_directions = generate_reference_directions(self.n_objs, self.granularity)

    def update_search_space(self, search_space):
        
        self.space = search_space
        self.random_state = np.random.RandomState()
        self.population = []

        for _ in range(self.population_size):
            self._random_generate_Gene_panel()  
             
    def _random_generate_Gene_panel(self):
        is_rand = dict()
        for item in self.space:
            is_rand[item] = True
        config = random_config_generator(self.space, is_rand, self.random_state)
        self.population.append(Gene_panel(config=config))

    def generate_multiple_panels(self, parameter_id_list, **kwargs):
        
        result = []
        for parameter_id in parameter_id_list:
            res = self.generate_panel(parameter_id, **kwargs)
            self.num_running_trials += 1
            result.append(res)
        return result
    
    
    def generate_panel(self, parameter_id, **kwargs):
        
        if not self.population:
            raise RuntimeError('The population is empty')

        if self.num_running_trials >= self.population_size:
            print("Population_size is suggested to be larger than Concurrency")
            self.unsatisfied += 1
            self.param_ids.append(parameter_id)
            raise RuntimeError('Population_size is suggested to be larger than Concurrency')

        return self._generate_Gene_panel(parameter_id) 
    
    def _generate_Gene_panel(self, parameter_id):
        pos = -1
        for i in range(len(self.population)):
            if self.population[i].result is None:
                pos = i
                break
        if pos != -1:
            indiv = copy.deepcopy(self.population[pos])
            self.population.pop(pos)
        else:
            parent = random.choice(self.population)
            space = list(parent.config.keys())
            mutation_pos = space[random.randint(0, len(space)-1)]
            is_rand = {i: i == mutation_pos for i in self.space}
            config = random_config_generator(self.space, is_rand, self.random_state, parent.config)
            indiv = Gene_panel(config=config)

        self.running_trials[parameter_id] = indiv
        return indiv.config
    
    def receive_trial_result(self, parameter_id, **kwargs):
        # try:
        scores = self._extract_scalar_reward(parameter_id)
        if not self.objective_list:
            self.objective_list = list(scores.keys())
        
        if parameter_id not in self.running_trials:
            raise RuntimeError('Received parameter_id %s not in running_trials.', parameter_id)
        
        indiv = Gene_panel(config=self.running_trials[parameter_id].config, result=scores)
        self.running_trials.pop(parameter_id)
        self.population.append(indiv)
        
        if len(self.population) >= 2 * self.population_size:
            self.population = self._survival_selection()

        reward=sum(scores.values())
        if self.optimize_mode != 'maximize':
            reward = -reward   
        with open('reward.txt', 'a') as ffff:
            ffff.write(str(reward) + '\n')
        return [True, scores]
              
    def _survival_selection(self):
        combined = self.population
        fronts = fast_non_dominated_sort(combined)
        new_population = []
        for front in fronts:
            if len(new_population) + len(front) <= self.population_size:
                new_population.extend([combined[i] for i in front])
            else:
                remaining = self.population_size - len(new_population)
                partial_front = [combined[i] for i in front]
                associations = associate_to_reference(partial_front, self.reference_directions, self.objective_list)
                selected_indices = self._niching_selection(associations, remaining)
                new_population.extend([partial_front[i] for i in selected_indices])
                break
        return new_population

    def _niching_selection(self, associations, num_select):
        from collections import Counter
        count = Counter(associations)
        selected = []
        while len(selected) < num_select:
            least_crowded = min(count, key=lambda x: count[x])
            indices = [i for i, a in enumerate(associations) if a == least_crowded and i not in selected]
            if indices:
                selected.append(indices[0])
                count[least_crowded] += 1
            else:
                break
        return selected
    
    def trial_end(self, parameter_id, success, **kwargs):
        self.num_running_trials -= 1
        if not success:
            self.running_trials.pop(parameter_id)
            self._random_generate_Gene_panel()
        if self.unsatisfied > 1:
            param_id = self.param_ids.popleft()
            config = self._generate_Gene_panel(param_id)
            self.unsatisfied -= 1
            self.num_running_trials += 1

    def _extract_scalar_reward(self, param_id):
        if not os.path.exists(os.path.join(self.panel_score_path, str(param_id)+'_scores.csv')):
            return {}
        scores_df = pd.read_csv(os.path.join(self.panel_score_path, str(param_id)+'_scores.csv'))
        scores=scores_df.iloc[0].to_dict()       
        return scores