import math
import os
import re
from matplotlib import cm, pyplot as plt
import numpy as np



sub_dirs = [x[0] for x in os.walk('numbered_jobs')]

#Loading data
analysis_list = list()
for sub_dir in sub_dirs:
    dir_split = sub_dir.split('\\')
    if len(dir_split) == 4:
        percent = int(dir_split[1])
        num_rings = int(dir_split[2])
        
        with open(f'{sub_dir}\\material_output_2.out') as file:
            text = file.read()
            regex_search = re.findall(r'(.{3,4})\s+=\s+(.+)', text)
        if not regex_search:
            print(sub_dir)
        modulus_dict = dict()
        for modulus, value in regex_search:
            modulus_dict[modulus] = float(value)

        analysis_object = {
            'percent': percent,
            'num_rings': num_rings,
            'elastic_moduli': modulus_dict
        }

        analysis_list.append(
            analysis_object
        )


#Getting predicted G23 as opposed to actual (linear isotropy)
#TODO Propogate error bars
percentages = np.arange(5,41,5)
num_rings = np.arange(5,51,5)
for chosen_percent in percentages:
    val_dict = dict()
    for item in analysis_list:
        if item['percent'] == chosen_percent:
            moduli = item['elastic_moduli']
            G_23 = moduli['G23']
            G_23_predicted = moduli['E22'] / (2*(1+moduli['NU23']))
            
            if item['num_rings'] not in val_dict:
                val_dict[item['num_rings']] = list()
            val_dict[item['num_rings']].append(
                100 * abs(G_23 / G_23_predicted - 1)
            )
    for key in val_dict.keys():
        val_dict[key] = np.average(np.array(val_dict[key]))

    dict_sorted = sorted(val_dict.items(), key= lambda x: x[0])
    x,y = zip(*dict_sorted)
    plt.xlabel('Number of rings')
    plt.ylabel('Percent error (G23)')
    plt.title(f'Isotropy (σ = {chosen_percent}%μ)')
    plt.plot(x,y)
    plt.savefig(f'figures\\{chosen_percent}_ISOTROPY.png')
    plt.cla()

#Gets the parameters of each value
diff_keys = analysis_list[0]['elastic_moduli'].keys()
for param in diff_keys:
    for chosen_percent in percentages:
        val_dict = dict()
        for item in analysis_list:
            if item['percent'] == chosen_percent:
                if item['num_rings'] not in val_dict:
                    val_dict[item['num_rings']] = list()
                val_dict[item['num_rings']].append(
                    item['elastic_moduli'][param]
                )
        for key in val_dict.keys():
            val_dict[key] = np.average(np.array(val_dict[key]))
        
        dict_sorted = sorted(val_dict.items(), key = lambda x: x[0])
        x,y = zip(*dict_sorted)
        plt.plot(x,y)
        plt.xlabel('Number of Fibers')
        plt.ylabel(param)
        plt.title(f'{param} (σ = {chosen_percent}%μ)')
        plt.savefig(f'figures\\{chosen_percent}_{param}.png')
        plt.cla()


#Gets 3d plots
for param in diff_keys:


    X, Y = np.meshgrid(percentages, num_rings)
    def func(percent, n_r):
        valid_items = list()
        for item in analysis_list:
            if item['num_rings'] != n_r:
                continue
            if item['percent'] != percent:
                continue
            valid_items.append(item)
        item_params = list(map(
            lambda item: item['elastic_moduli'][param],
            valid_items
        ))
        return np.mean(item_params)
    func_vec = np.vectorize(func)
    Z = func_vec(X, Y)

    fig, ax = plt.subplots(subplot_kw={'projection':'3d'})
    ax.plot_surface(X, Y, Z, cmap=cm.Blues)
    ax.set_xlabel('σ/μ')
    ax.set_ylabel('Number of fibers')
    plt.title(param)
    plt.savefig(f'figures\\{param}_3D.png')
    plt.cla()