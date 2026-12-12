#!/usr/bin/env python
# coding: utf-8

# In[1]:


import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import sys
import os
import pingouin as pg
import scipy.stats as stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from matplotlib.lines import Line2D
import matplotlib.lines as mlines
import math
import seaborn as sns
import pickle
import h5py
import heapq
import maskdb_parsing as maskdb
from sklearn.decomposition import PCA
from scipy.stats import norm
from matplotlib import gridspec


# In[27]:


##read raw data##
wdir = '/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/doc/submission_2025/Supplementary_tables/'
df_arena_new = pd.read_excel(wdir+'Table S3 Behavior data of selective breeding.xlsx', sheet_name = 'raw data')
df_arena_new.head()


# In[31]:


##read normalized data##
df_behavior_norm = df_arena_new.copy()
for param in df_arena_new.select_dtypes(include='number').columns:
    df_behavior_norm[param+'_norm'] = (df_behavior_norm[param]-df_behavior_norm[param].mean())/df_behavior_norm[param].std()
df_behavior_norm


# In[103]:


##plot normalized data##
df_plot2 = df_behavior_norm.loc[df_behavior_norm['Generation']=="S1"]
df_plot = df_behavior_norm.loc[df_behavior_norm['Generation']!='S1'].sort_values(by=['Generation','Category'])
params = df_behavior_norm.loc[:,df_behavior_norm.columns.str.endswith('norm')].columns
params = params[~params.str.split('_').str[0].isin(['Velocity', 'TD'])].to_list()+params[params.str.split('_').str[0].isin(['Velocity', 'TD'])].to_list()

fig = plt.figure(figsize=(8.5,7))
gs = gridspec.GridSpec(len(params), 2, figure=fig, width_ratios=[1, 8],wspace=0.05)

for i,param in enumerate(params):

    ax0 = fig.add_subplot(gs[2*i])
    ax1 = fig.add_subplot(gs[2*i+1])
    upper_limit = df_plot[param].mean()+1.96*df_plot[param].std()
    lower_limit = df_plot[param].mean()-1.96*df_plot[param].std()
    
    upper_limit2 = df_plot2[param].mean()+1.96*df_plot2[param].std()
    lower_limit2 = df_plot2[param].mean()-1.96*df_plot2[param].std()
    sns.violinplot(
    x="Generation",
    y=param,
    hue="Category",
    data=df_plot.loc[(df_plot[param] > lower_limit) & (df_plot[param] < upper_limit)],
    ax=ax1,
    palette=["#DE8CBB", "#B0DAEF"],
    split=True,  # Splits the violin into two halves for the two hue categories
    inner="quart",  # Draws quartile lines inside (or use "box" / None)
    )
    
    sns.violinplot(x="Generation", y=param,
                data = df_plot2.loc[(df_plot2[param]>lower_limit2)&(df_plot2[param]<upper_limit2)],ax=ax0, 
                palette = ['#D9D9D9'],inner="quart")

    ax0.set_yticks(np.arange(-2,3,1))
    ax0.set_yticklabels(labels = np.arange(-2,3,1).round(1),size=9)
    if param == 'DZTD_norm':
        param = 'TDDZ'
    #ax0.set_ylabel(param.split('_')[0],size=20)
    ax0.set_xlabel('')
    ax0.set_ylabel('')
    ax0.spines['top'].set_visible(False)
    ax0.spines['right'].set_visible(False)
    ax0.set_xticklabels('')
    ax0.set_yticklabels(np.arange(-2,3,1))
    ax0.tick_params(axis='both',width=0, length=0)
    
    ax1.set_yticks(np.arange(-2,5,1))
    ax1.set_yticklabels('')
    ax1.set_xticklabels('')
    ax1.tick_params(axis='both',width=0, length=0)
    ax1.set_ylabel('')
    ax1.set_xlabel('')
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.spines['left'].set_visible(False)
    ax1.legend("",frameon=False, loc = [0, 0.9])

plt.show()


# In[117]:


##plot raw data##
df_plot2 = df_arena_new.loc[df_arena_new['Generation']=="S1"]
df_plot = df_arena_new.loc[df_arena_new['Generation']!='S1'].sort_values(by=['Generation','Category'])
params = df_arena_new.select_dtypes(include=np.number).columns
params = params[~params.str.split('_').str[0].isin(['Velocity', 'TD'])].to_list()+params[params.str.split('_').str[0].isin(['Velocity', 'TD'])].to_list()

fig = plt.figure(figsize=(8.5,7))
gs = gridspec.GridSpec(len(params), 2, figure=fig, width_ratios=[1, 8],wspace=0.05)

for i,param in enumerate(params):
    
    ax0 = fig.add_subplot(gs[2*i])
    ax1 = fig.add_subplot(gs[2*i+1])
    upper_limit = df_plot[param].mean()+1.96*df_plot[param].std()
    lower_limit = df_plot[param].mean()-1.96*df_plot[param].std()

    

    #sns.boxplot(x="Generation", y=param,hue='Category',
                #data = df_plot.loc[(df_plot[param]>lower_limit)&(df_plot[param]<upper_limit)],
                #ax=ax1, palette = ['#DE8CBB','#B0DAEF'],fliersize=0,width=0.7)
    
    
    upper_limit2 = df_plot2[param].mean()+1.96*df_plot2[param].std()
    lower_limit2 = df_plot2[param].mean()-1.96*df_plot2[param].std()
    sns.violinplot(
    x="Generation",
    y=param,
    hue="Category",
    data=df_plot.loc[(df_plot[param] > lower_limit) & (df_plot[param] < upper_limit)],
    ax=ax1,
    palette=["#DE8CBB", "#B0DAEF"],
    split=True,  # Splits the violin into two halves for the two hue categories
    inner="quart",  # Draws quartile lines inside (or use "box" / None)
    )
    
    sns.violinplot(x="Generation", y=param,
                data = df_plot2.loc[(df_plot2[param]>lower_limit2)&(df_plot2[param]<upper_limit2)],ax=ax0, 
                palette = ['#D9D9D9'],inner="quart")

    lower_limit = int(lower_limit.round())
    upper_limit = int(upper_limit.round())
    ax0.set_yticks(np.arange(lower_limit,upper_limit+1, upper_limit-lower_limit))
    ax0.set_yticklabels(labels = np.arange(lower_limit,upper_limit+1,upper_limit-lower_limit),size=9)
    if param == 'DZTD_norm':
        param = 'TDDZ'
    #ax0.set_ylabel(param.split('_')[0],size=20)
    ax0.set_xlabel('')
    ax0.set_ylabel('')
    ax0.spines['top'].set_visible(False)
    ax0.spines['right'].set_visible(False)
    ax0.set_xticklabels('')
    ax0.tick_params(axis='both',width=0, length=0)
    
    ax1.set_yticks(np.arange(lower_limit,upper_limit+1,upper_limit-lower_limit))
    ax1.set_yticklabels(labels = np.arange(lower_limit,upper_limit+1,upper_limit-lower_limit).round(1),size=9)
    ax1.set_yticklabels('')
    ax1.set_xticklabels('')
    ax1.tick_params(axis='both',width=0, length=0)
    ax1.set_ylabel('')
    ax1.set_xlabel('')
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.spines['left'].set_visible(False)
    ax1.legend("",frameon=False, loc = [0, 0.9])

plt.show()


# In[ ]:


########################
### statistical test ###
########################
def symbolize(x):
    if x>0.05:
        return 'ns'
    elif x>0.01:
        return '*'
    elif x>0.001:
        return '**'
    elif x>0.0001:
        return '*'*3
    else:
        return '*'*5
stats_dic = {}
checkpoint = 2
while checkpoint>0:
    x_index=[]
    y_index=[]
    for generation in np.sort(df_behavior_norm['Generation'].unique())[1:]:
        ttest_res_list = [] 
        for param in df_behavior_norm.loc[:,df_behavior_norm.columns.str.endswith('norm')].columns:
            x = df_behavior_norm.loc[(df_behavior_norm['Generation'] == generation)&(df_behavior_norm['Category']=='SDA')][param]
            x = x[(x>x.mean()-1.96*x.std())&(x<x.mean()+1.96*x.std())]
            y = df_behavior_norm.loc[(df_behavior_norm['Generation'] == generation)&(df_behavior_norm['Category']=='VDA')][param]
            y = y[(y>y.mean()-1.96*y.std())&(y<y.mean()+1.96*y.std())]

            sample_size=min(len(x),len(y), 35)
            x_temp = x.sample(sample_size)
            y_temp = y.sample(sample_size)
            pval = pg.ttest(x_temp,y_temp).iloc[0,3]
            x_index+=list(x_temp.index)
            y_index+=list(y_temp.index)
            ttest_res_list.append(pval)
        stats_dic.update({generation:ttest_res_list})
    df_stats = pd.DataFrame(stats_dic)
    checkpoint = df_stats.loc[df_stats['S2']<0.05].shape[0]
df_stats.index = df_behavior_norm.loc[:,df_behavior_norm.columns.str.endswith('norm')].columns
df_stats.applymap(lambda x: symbolize(x))

