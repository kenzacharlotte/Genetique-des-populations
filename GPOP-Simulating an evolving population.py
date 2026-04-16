#!/usr/bin/env python
# coding: utf-8

# # GPOP: simulating an evolving population

# The objective of the project is the simulation of a simple population-genetics model to observe the influence of genetic drift, mutations, selection and population structure on the evolution of the population. The simulations will be done using a clonal version of the Wright-Fisher model:
# - The population is formed by N haploid individuals, each one carrying one allele for a given locus.
# - The population evolves with constant population size and discrete non-overlapping generations.
# - Each individual in generation t+1 is a copy of a randomly selected individual in generation t.
# 
# According to the situation to be studied, the selection can be fitness dependent, or mutations between parent and offspring may appear with some mutation rate.
# 

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
import random
import seaborn as sns
import pandas as pd
from statistics import stdev


# ## I - Genetic drift
# Study a finite population without selection and mutation, but initialized with two different alleles A and B having allele frequencies $p$ and $q = 1 – p$.
# ### Simulate the population to (a) trace the allele frequencies over time
# <font color="DarkBlue">Let $P_{t}(i)$ be the probability to have $i$ alleles A in generation $t$, with $\sum_{i=0} ^{N} P_{t}(i)=1$
# 
# <font color="DarkBlue"> Let $P_{i\rightarrow j}$ be the transition probability from $i$ A alleles in generation $t$ to $j$ A alleles :
# 
# <font color="DarkBlue"> $$P_{i\rightarrow j}=\binom{N}{j}(\frac{i}{N})^j(1-\frac{i}{N})^{N-j}$$
#  
# <font color="DarkBlue"> The binomial coefficient $\binom{N}{j}$: represents the number of different ways to choose j elements out of N elements 
#     
# <font color="DarkBlue"> $(\frac{i}{N})^j$ is the probability that among the $N$ alleles in the population, $j$ are alleles A, given that there are $i$ alleles A in the previous state. This corresponds to the probability of drawing $j$ alleles A from $N$ alleles when $i$ are initially present.
# 
# <font color="DarkBlue"> $(1-\frac{i}{N})^{N-j}$ represents the probability that among the $N$ alleles in the population, $(N-j)$ are not alleles A, given that there was $i$ alleles A in the previous state. This corresponds to the probability of drawing $(N-j)$ non-A alleles from $N$ alleles when $i$ are initially present.
#     
# <font color="DarkBlue"> **Analytical results** : ???

# In[2]:


def Simulate_Finite_Population(N, p):
    """
    Function that simulate a finite haploid population (without selection and mutation) with two different alleles.
    Returns a dictionnary containing the frequency of A and B alleles at each generation. 
    The simulation stops, when one of the 2 alleles is fixed.
    
    PARAMETERS:
    - N : (int) size of the population
    - p : (float) frequency of the allele A
    
    RETURN:
    - FREQUENCY : (dic) contains the allele frequencies over time
    """
    # I - INITIALIZATION
    # Initial allele frequencies
    q = 1 - p
    FREQUENCY = {"A":[p], "B":[q]} # Dictionary to store frequencies over time
    
    # Initialize population
    population = np.random.choice(['A', 'B'], size=N, p=[p, q])
    np.random.shuffle(population)
 
        
    # II - SIMULATION OVER TIME
    while True:
     
        # Calculate current allele frequencies
        count_A = np.count_nonzero(population == 'A')
        count_B = np.count_nonzero(population == 'B')
        
        p = count_A / N
        q = count_B / N
            
        FREQUENCY["A"].append(p)
        FREQUENCY["B"].append(q)
            
        # Generate next generation
        new_population = np.random.choice(['A', 'B'], size=N, p=[p, q])
        np.random.shuffle(new_population)
        population = new_population
        
            # Check if all alleles in subpop are fixed (either A, B)
        if np.all(population == population[0]):
            break

    return FREQUENCY


# ### SIMULATION: evolution of allele frequency over time

# In[3]:


N = 400 # Size of the population
p = 0.3 # Frequency of the allele A

col = {"A":"#1A237E","B":"#64B5F6"}
# SIMULATION
Fq = Simulate_Finite_Population(N, p)
plt.figure(figsize=(7, 4))
for K in ['A','B']:
    lab = f'$f_{K}$'
    plt.plot(Fq[K],label=lab, color = col[K])

plt.title(f"Allele frequency over time")
plt.legend()
plt.xlabel('generations')
plt.ylabel('frequency')
sns.despine(top=True, right=True)
#plt.savefig("Figures/AlleleFrequencyOverTime.2.png")
# Afficher le graphique
plt.show()


# ### (b) Determine the fixation probability of allele A in dependence of p;
# 

# In[7]:


def Fixed_A(N,p,gen):
    """
    Function that returns the allele frequencies of A and B after a given time.
    
    PARAMETERS:
    - N : (int) size of the population
    - p : (float) frequency of the allele A
    - gen : (int) number of generation the simulations lasts
    
    RETURN:
    - FREQUENCY : (dic) contains the allele frequencies over time
    """
    # I - INITIALIZATION
    # Initial allele frequencies
    q = 1 - p
    FREQUENCY = {"A":[p], "B":[q]} # Dictionary to store frequencies over time
    
    # Initialize population
    population = np.random.choice(['A', 'B'], size=N, p=[p, q])
    np.random.shuffle(population)
 
        
    # II - SIMULATION OVER TIME
    while gen>0:
        # Check if all alleles in subpop are fixed (either A, B)
        if np.all(population == "A"):
            p,q= 1,0
            FREQUENCY["A"].append(p)
            FREQUENCY["B"].append(q)
            break
        if np.all(population == "B"):
            p,q= 0,1
            FREQUENCY["A"].append(p)
            FREQUENCY["B"].append(q)
            break
            
        # Calculate current allele frequencies
        count_A = np.count_nonzero(population == 'A')
        count_B = np.count_nonzero(population == 'B')
        
        p = count_A / N
        q = count_B / N
            
        FREQUENCY["A"].append(p)
        FREQUENCY["B"].append(q)
            
        # Generate next generation
        new_population = np.random.choice(['A', 'B'], size=N, p=[p, q])
        np.random.shuffle(new_population)
        population = new_population
        gen -=1

    return FREQUENCY


# In[38]:


def Fixation_of_Allele_A(N,p,gen,simu):
    """
    Computes the fixation probability of allele A given its initial allele frequency p after a given time
    
    PARAMETERS:
    - N (int): size of the population 
    - p (float): frequency of the allele A
    - gen (int): number of generation
    - simu (int): number of simulation
    
    RETURN:
    - fixed (float): probability of fixation of the allele A given p, N and 
    """
    fq_p = []
    fix = 0 
    
    for i in range(simu):
        f_A = Fixed_A(N, p, gen)["A"][-1]
        # Check if allele A is fixed
        if f_A == 1:
            fq_p.append(f_A)
        else:
            fq_p.append(0)
    return np.mean(fq_p)


# ### SIMULATION: estimation of probability of fixation in dependence of $p$

# In[44]:


N = 400
p = 0.5
gen = 1000
simu = 100
Fixation_of_Allele_A(N,p,gen,simu)


# In[45]:


fq = np.linspace(0,1,30)
probaFix = []
for f in fq:
    probaFix.append(Fixation_of_Allele_A(N,f,gen,simu))


# In[52]:


col = {"A":"#1A237E","B":"#64B5F6"}
plt.plot(fq,probaFix,color=col["A"])
plt.xlabel('p frequency')
plt.ylabel('probability of fixation of A')
sns.despine(top=True, right=True)
plt.savefig("Figures/ProbabilityOfFixationInDependenceOfp.png")
plt.show()


# In[9]:


N = 100 # Size of the population
time = 400 # Number of generation
nb_simu = 20 # Number of simulations
p = 0.3
p_list = Fixation_of_Allele(N,p,time,nb_simu)


# In[144]:


error=[]
for col in df.T.columns:
    error.append(stdev(df.T[col]))


# In[170]:


mean=list(df.mean(axis = 1))


# In[179]:


fig, ax = plt.subplots()
ax.scatter(fq,mean)
plt.errorbar(fq,mean,error, capsize=5)
ax.set_xlabel("p initial")
ax.set_ylabel("fixation probability of A")
sns.despine()


# ### SIMULATION: trace the probability of fixation of A in dependence of p

# In[22]:


N = 100 # Size of the population
time = 400 # Number of generation
nb_simu = 20 # Number of simulations
fix_dep_fq = []
fq = np.linspace(0,1,30)
#for c in range(len(fq)):
 #   fix_dep_fq.append(Fixation_of_Allele(N,fq[c],time,nb_simu))
#data = fix_dep_fq
#df = pd.DataFrame(data, index=fq)
#df = df.T
#df.to_csv("proba_fix_A_dep_p.csv", index=False)


# The pandas data frame is structured as follow:
# - each row corresponds to one simulation
# - each column corresponds to the initial frequency of p
# - the value 
# Here we binarize the matrix: 1 if A is fixed; 0 otherwise. (B could also be fixed, as both alleles can be present.)

# In[31]:


df = pd.read_csv("proba_fix_A_dep_p.csv") 
df[df<1]=0
#df


# In[34]:


len(mean)


# In[24]:


# Plotting
fig, ax = plt.subplots()
error=[]
for col in df.columns:
    error.append(stdev(df[col]))
mean=list(df.mean(axis = 0))

plt.errorbar(fq,mean,error,fmt='o',color="black",capsize=5)
ax.set_xlabel("p initial")
ax.set_ylabel("fixation probability of A")
sns.despine()


# In[39]:


N = 100 # Size of the population
p = 0.8 # Frequency of the allele A
time = 400 # Number of generation
nb_simu = 20 # Number of simulations
Fixation_of_Allele(N,p,time,nb_simu)


# In[26]:


# SIMULATIONS 
N = 100 # Size of the population
p = 0.8 # Frequency of the allele A
time = 400 # Number of generation
nb_simu = 20 # Number of simulations
fix = 0 # Count the number of time the allele A has been fixed among all the simulations
mat_simu= []
# Determine the fixation probability of allele A with several simulations 
plt.figure(figsize=(7, 4))
cmap = plt.cm.get_cmap("Spectral")


for i in range(nb_simu):
    v = Simulate_Finite_Population(N, p, time)
    mat_simu.append(v)
    #lab = f'{i}'
    plt.plot(v["p"],color = cmap(i/50))
    if v["p"][-1]==1 :
        fix+=1
plt.title(f"Allele frequency of allele A of frequency p={p} after {nb_simu} simulations")
plt.
#plt.legend()
sns.despine(top=True, right=True)
plt.show()

print(f"After {nb_simu} simulations, the probability of fixation of the allele A is: {fix/nb_simu}\n- Population size: {N}   \n- {time} generations")       


# In[35]:


fig, axes = plt.subplot_mosaic([["A", "B"],
                                ["C","."]], figsize=(13, 8), dpi=150)
cmap = plt.cm.get_cmap("Spectral")

axes["A"].plot(Fq["p"],color=cmap(1/20),linewidth=1.8,label="p")
axes["A"].plot(Fq["q"],color=cmap(19/20),linewidth=1.8,label="q")
axes["A"].set_ylabel("Allele frequency")
axes["A"].set_xlabel("Number of generation")
axes["A"].set_title("Allele frequencies over time")
axes["A"].legend()

axes["B"].plot(fq,mean,color=cmap(1/20),linewidth=1.8)
axes["B"].set_ylabel("Fixation probability")
axes["B"].set_xlabel("Allele frequency")
axes["B"].set_title(f"Frequency of allele A for {nb_simu} simulations")

sns.despine(top=True, right=True)
fig.tight_layout(pad=0.1)


# In[ ]:


cmap = plt.cm.get_cmap("Spectral")
color = cmap(i/50)


# In[ ]:


cmap(1/2)


# ### (c) estimate the expected fixation time (number of generations) in dependence of N. Simulation results are to be compared to the analytical results derived in the lectures.
# <font color="DarkBlue"> **Theory** : expected allele frequency does not change over time.
# 
# <font color="DarkBlue"> **Analytical results** : ???

# In[47]:


def Fixation_time(N, p):
    # I - INITIALIZATION
    # Initialize population with the given allele frequency
    pop = np.zeros(N)
    pop[:int(p * N)] = 1
    np.random.shuffle(pop)
    
    gen = 0
    while True:
        # Check if all alleles are fixed (either 0 or 1)
        if np.all(pop == pop[0]):
            break
        # Create the next generation
        next_gen = np.random.choice(pop, N)
        pop = next_gen
        gen += 1
    return gen

# Example usage
N = 100  # Population size
p = 0.5  # Initial allele frequency
#print(Expected_Fixation_time(N, p))


# In[49]:


def Expected_Fixation_time(N,p,simu):
    GEN = []
    for s in range(simu):
        GEN.append(Fixation_time(N,p))
    return GEN


# In[72]:


p = 0.9
N = (50)
simu = 50
SIMU = Expected_Fixation_time(N,p,simu)
print("Moyenne: ",np.mean(SIMU),"\nÉcart-type: ",stdev(SIMU))


# ## II - Coalescent model
# Simulate a population of $N = 100$ individuals until all alleles are identical by descent. Select several random samples of size $n = 2,3,4,5$ from the population and measure the number of generations to the first coalescent event. Are these consistent with the analytical expressions for the expectations $E(T_n)$ ? Note again in this analysis, that our population now has $N$ alleles and not $2N$.
# 
# <font color="DarkBlue"> **Analytical results** : ???
# 
# **Note:** The mathematical derivations were done for $1 < n << N$. You will observe deviations in particular when using n being comparable in size to N.
# 
# <font color="DarkBlue"> **Explain why** : ???
# 
# 

# In[74]:


def SimulateCoalescent(N, n):
    """
    Function that simulate the coalescent model.
    Select a random sample from the population and measure the number of generations to the first coalescent event. 
    
    PARAMETERS:
    - N (int): number of individuals
    - n (int): sample size
    
    RETURN:
    - Tn (float): number of generations to the first coalescent event
    """    
    # I - INITIALIZATION
    population = list(range(1, N+1)) # Create a population of size N
    sampled_individuals = random.sample(population, n) # Sample random individuals from the population 
    Tn = 0 # Number of generations
    rn = n # Remaining lineages

    # II - GO BACK IN TIME
    while rn > 1:
        pi = 1-rn*(rn-1)/(2*N) # Probability that 2 alleles have undergone a coalescence in the last generation
        if random.random() < pi: # If no event of coalescence
            Tn += 1 # Back in time          
        else : # Event of coalescence
            Tn += 1 # Back in time     
            rn -= 1 # Drop one lineage
    return Tn


# In[75]:


# SIMULATIONS
population_size = 300 # Size of the population
#sample_size =   # Select several random samples of size n = 2,3,4,5 
simulations = 1000

test = []
for i in range(2,5):
    total_generations = sum(SimulateCoalescent(population_size, i) for _ in range(simulations))
    average_generations = total_generations / simulations
    print(f"Average generations to MRCA: {average_generations}")
    test.append(average_generations)


# ## III - Mutations in the infinite-allele model
# 
# Start from an initially homogeneous population of $N$ identical alleles. Simulate the population as described before, but with a mutation rate $\mu$ measured in mutations/allele/generation.
# Each mutation leads to a new allele. 
# 
# Trace the fixation index (probability that two randomly chosen alleles are identical) over time. Is the result coherent with the balance between genetic drift and mutation derived in the lectures?
# 
# Fixation index $F(t)$ is calculated at each generation: $\sum_{i=1} ^{k}(\frac{n_i}{N})^2$ where $k$ is the number of distinct alleles at generation $t$, and $n_i$ is the count of the i-th allele.

# In[78]:


def simulate_infinite_allele_model(N, mu, generations):
    # Initialize the population with all identical alleles
    population = np.zeros(N, dtype=int)
    fixation_indices = []

    for gen in range(generations):
        # Mutation step
        for i in range(N):
            if np.random.rand() < mu:
                population[i] = gen * N + i  # Unique new allele

        # Calculate the fixation index
        unique, counts = np.unique(population, return_counts=True)
        fixation_index = np.sum((counts / N) ** 2)
        fixation_indices.append(fixation_index)

    return fixation_indices

# Parameters
N = 100  # Population size
mu = 0.01  # Mutation rate
generations = 200  # Number of generations

# Run the simulation
fixation_indices = simulate_infinite_allele_model(N, mu, generations)

# Plot the results
plt.plot(fixation_indices)
plt.xlabel('Generation')
plt.ylabel('Fixation Index (Probability of Identity)')
plt.title('Fixation Index over Time in Infinite-Allele Model')
plt.show()


# ## IV - Selection
# Introduce selection into the population, considering a two-allelic locus with alleles A of fitness 1, and B of fitness 1+s. The fitness is realized by selecting a parent allele with a probability proportional to fitness from the parent population. Follow the fraction of allele B over time.

# In[16]:


def Simulate_Finite_Population_With_Selection(N, p, s):
    """
    Function that simulate a finite haploid population with two different alleles A, B.
    - A fitness = 1
    - B fitness = 1+s
    The parent allele is selected with a probability proportional to fitness from the parent population. 
    This function follow the frequency of allele B over time until one alle is fixed in the population.
    
    PARAMETERS:
    - N : (int) size of the population
    - p : (float) frequency of the allele A
    - s : (int-float) selection coefficient 
    
    RETURN:
    - Q_freq : (list) List containing the frequency at each generation of the allele B
    """
    # I - INITIALISATION
    # Initialize population with the given allele frequency
    pop = np.zeros(N)
    pop[:int(p * N)] = 1
    np.random.shuffle(pop)
    Q_freq = [1-p]
    w_p = 1
    w_q = 1 + s
    gen = 0
    while True:
        # Calculate the current allele frequencies
        p = np.mean(pop)
        q = 1 - p
        
        # Calculate mean fitness
        mean_fitness = p * w_p + q * w_q
        
        # Calculate the relative fitness of each genotype
        p_fit = (w_p * p) / mean_fitness
        q_fit = (w_q * q) / mean_fitness
        
        # Generate the next generation
        new_pop = np.random.choice([0, 1], size=N, p=[q_fit, p_fit])
        # Check if all alleles are fixed (either 0 or 1)
        if np.all(new_pop == new_pop[0]):
            Q_freq.append(1)
            break
        
        # Update population
        pop = new_pop
        
        # Update frequency list
        Q_freq.append(1 - np.mean(pop))
        
    return Q_freq


# In[20]:


N = 100
p = 0.9
s = 0.1
Simulate_Finite_Population_With_Selection(N, p, s)


# ## V - Clonal interference
# Use the setting of Task 4 to observe the evolution of a population with a three-allelic locus. Allele A with fitness 1 is initially dominant (pA = 0.79), allele B with fitness 1.05 less frequent (pB = 0.2) and allele C with fitness 1.1 rare (pC = 0.01). Follow the allele frequencies over time (and for various N), and use the results to explain the concept of clonal interference. Note: You may need to vary the population size to see the effect of clonal interference.

# In[43]:


def Simulate_Clonal_Inference(N):
    """
    Function that simulates a finite haploid population with 3 different alleles A, B and C.
    - A fitness = 1
    - B fitness = 1.05
    - C fitness = 1.1
    The parent allele is selected with a probability proportional to fitness from the parent population. 
    This function follows the frequency of alleles over time until one allele is fixed in the population.
    
    PARAMETERS:
    - N : (int) size of the population
    
    RETURN:
    - Frequencies : (Dict) Dictionary containing the frequency of each allele over time
    """
    # Initial allele frequencies and fitness values
    p_A, p_B, p_C = 0.79, 0.2, 0.01
    w_A, w_B, w_C = 1, 1.05, 1.1

    # Initialize population
    population = np.random.choice(['A', 'B', 'C'], size=N, p=[p_A, p_B, p_C])
    np.random.shuffle(population)
    
    # Dictionary to store frequencies over time
    Frequencies = {"A": [p_A], "B": [p_B], "C": [p_C]}

    while True:
        # Calculate current allele frequencies
        count_A = np.count_nonzero(population == 'A')
        count_B = np.count_nonzero(population == 'B')
        count_C = np.count_nonzero(population == 'C')
        
        p_A = count_A / N
        p_B = count_B / N
        p_C = count_C / N
        
        # Store frequencies
        Frequencies["A"].append(p_A)
        Frequencies["B"].append(p_B)
        Frequencies["C"].append(p_C)
        
        # Calculate mean fitness
        W = w_A * p_A + w_B * p_B + w_C * p_C
        
        # Calculate relative fitness of each genotype
        p_Afit = (w_A * p_A) / W
        p_Bfit = (w_B * p_B) / W
        p_Cfit = (w_C * p_C) / W
        
        # Generate next generation
        new_population = np.random.choice(['A', 'B', 'C'], size=N, p=[p_Afit, p_Bfit, p_Cfit])
        population = new_population
        
        # Check if all alleles are fixed (either A, B, or C)
        if np.all(population == population[0]):
            break
                        
    return Frequencies


# In[38]:


ABC = Simulate_Clonal_Inference(400)


# In[46]:


plt.plot(ABC["A"],label="p_A")
plt.plot(ABC["B"],label="p_B")
plt.plot(ABC["C"],label="p_C")
plt.title("Clonal inference (with fitness)")
plt.xlabel('Generation')
plt.ylabel('Frequencies')
plt.legend()
plt.show()


# ## VI - Population structure
# Divide the population of Task 1 now in 10 equally large sub-populations. Simulate the system with a complete separation of the sub-populations: parents are selected only in the same subpopulation, and no mutation, selection or migration exists. How does the evolution of the population change as compared to Task 1?
# 

# In[2]:


def Simulate_Finite_Population(N,p):
    """
    Function that simulates a finite haploid population with 2 different alleles A, B.

    PARAMETERS:
    - N : (int) size of the population
    -p : (float) frequency of allele b 
    
    RETURN:
    - Frequencies : (Dict) Dictionary containing the frequency of each allele over time
    """
    # Initial allele frequencies and fitness values
    q = 1-p
   
    # Initialize population
    population = np.random.choice(['A', 'B'], size=N, p=[p,q])
    np.random.shuffle(population)
    
    # Dictionary to store frequencies over time
    Frequencies = {"A": [p], "B": [q],}

    while True:
        # Calculate current allele frequencies
        count_A = np.count_nonzero(population == 'A')
        count_B = np.count_nonzero(population == 'B')
        
        p = count_A / N
        q = count_B / N
        
        # Store frequencies
        Frequencies["A"].append(p)
        Frequencies["B"].append(q)
        
        
        # Generate next generation
        new_population = np.random.choice(['A', 'B'], size=N, p=[p, q])
        population = new_population
        
        # Check if all alleles are fixed (either A, B, or C)
        if np.all(population == population[0]):
            break
                        
    return Frequencies


# In[12]:


A = Simulate_Finite_Population(100,0.8)
plt.plot(A["A"])
plt.plot(A["B"])


# In[23]:


lst = (A["A"])
nb_subpop = 10
k, m = divmod(len(lst), nb_subpop)

POP = []
for i in range(nb_subpop):
    start_index = i * k + min(i, m)
    end_index = (i + 1) * k + min(i + 1, m)
    subpop = lst[start_index:end_index]
    POP.append(subpop)
#for ele in POP: 
 #   print(len(ele))


# In[5]:


def Create_Subpop(population,n):
    """
    Function that creates n subpopulations from a given population:
    
    Parameters: 
    - population (list): list containing the alleles (shuffled)
    - n (int): number of subpopulations
    
    Returns: 
    - POP (list): list of list of size n, each index correspond to a subpopulation
    """
    POP = []
    k, m = divmod(len(population), n)
    
    for i in range(n):
        start_index = i * k + min(i, m)
        end_index = (i + 1) * k + min(i + 1, m)
        subpop = population[start_index:end_index]
        POP.append(subpop)
    return POP


# In[6]:


def Simulate_Population_Structure(N, p, struct):
    """
    Function that simulates a finite haploid population with 2 different alleles A, B.

    PARAMETERS:
    - N : (int) size of the population
    - p : (float) frequency of allele A 
    - struct : (int) number of subpopulations 
    
    RETURN:
    - Frequencies : (Dict) Dictionary containing the frequency of each allele over time
    """
    # I - INITIALIZATION
    # Initial allele frequencies
    q = 1 - p
    FREQUENCY = [] # Dictionary to store frequencies over time
    fix = [False] * struct
    
    # Initialize population
    population = np.random.choice(['A', 'B'], size=N, p=[p, q])
    np.random.shuffle(population)
    POPULATION = Create_Subpop(population, struct)
    
    # Initialize frequencies for each subpopulation
    for pop in range(len(POPULATION)):
        freq = {"A": [p], "B": [q]}
        N_pop = len(POPULATION[pop])
        
        count_A = np.count_nonzero(POPULATION[pop] == 'A')
        count_B = np.count_nonzero(POPULATION[pop] == 'B')
        p = count_A / N_pop
        q = count_B / N_pop
        
        FREQUENCY.append(freq)
        
    # II - SIMULATION OVER TIME
    while True:
        for pop in range(struct):
            # Calculate current allele frequencies
            count_A = np.count_nonzero(POPULATION[pop] == 'A')
            count_B = np.count_nonzero(POPULATION[pop] == 'B')
        
            p = count_A / N_pop
            q = count_B / N_pop
            
            FREQUENCY[pop]["A"].append(p)
            FREQUENCY[pop]["B"].append(q)
            
            # Generate next generation
            new_population = np.random.choice(['A', 'B'], size=N_pop, p=[p, q])
            np.random.shuffle(new_population)
            POPULATION[pop] = new_population
        
            # Check if all alleles in subpop are fixed (either A, B)
            if np.all(POPULATION[pop] == POPULATION[pop][0]):
                fix[pop] = True
                
        # Break the loop if all subpopulations have a fixed allele
        if np.all(fix):
            break

    return FREQUENCY


# In[78]:


suB = Simulate_Population_Structure(100, 0.5, 10)


# In[79]:


for ele in suB:
    plt.plot(ele["A"])
plt.ylabel("frequencies")
plt.xlabel("generations")
plt.show()


# ## VII - Migration
# Use the population of Task 6, but introduce a migration of a fraction m = 0.1 of each population towards and from randomly chosen subpopulations (i.e. the subpopulations exchange individuals, but remain of the same size). Estimate the expected fixation time and compare to Task 1.

# In[151]:


N = 100
p = 0.8
q= 1-p
population = np.random.choice(['A', 'B'], size=N, p=[p, q])
np.random.shuffle(population)
POPULATION = Create_Subpop(population, 10)
POPULATION


# In[56]:


def Migration(populations, migration_rate):
    """
    Funtion that from a population composed of subpopulations simulates migrration of individuals.
    
    PARAMETERS: 
    - populations: (list) list of list, each sublist corresponds to a subpopulation
    - migration_rate: (float) a migration rate that corresponds to the fraction of individuals that migrates
    
    RETURN: 
    - populations: (list) list of list, corresponds to the population after migration
    
    Note: 
    (1) each individual that migrates is chosen randomly,
    (2) each individual is exchanged with a randomly selected individual in another subpopulation
    """
    # Pour chaque population on choisi une population avec laquelle deux individus vont être échangés
    sub=0
    for subpop in (populations):
        sub+=1
        # fraction of population that will migrate
        for fraction in range(int(len(subpop)*migration_rate)):
            # Chose randomly another subpopulation to exchange one individual with
            target_subpop = random.randint(0, len(populations)-1)
            target_individual = random.randint(0, len(populations[target_subpop])-1)
            initial_individual = random.randint(0, len(subpop)-1)
            subpop[initial_individual],populations[target_subpop][target_individual] =populations[target_subpop][target_individual],subpop[initial_individual]
    return populations


# In[180]:


pop_post = Migration(POPULATION, 0.1)
pop_post


# In[42]:


def all_sublists_equal(lst):
    """
    Function to check if all elements in each sublist of a list are equal.

    PARAMETERS:
    - lst : (list of lists) list containing sublists to check

    RETURN:
    - (bool) True if all elements in each sublist are equal, False otherwise
    """
    for sublist in lst:
        if not all(element == sublist[0] for element in sublist):
            return False
    return True


# In[45]:


def Simulate_Population_Structure_With_Migration(N, p, struct, migration_rate):
    """
    Function that simulates a finite haploid population with 2 different alleles A, B.

    PARAMETERS:
    - N : (int) size of the population
    - p : (float) frequency of allele A 
    - struct : (int) number of subpopulations
    - migration_rate : (float) rate of migration
    
    RETURN:
    - POPULATION : (list of numpy arrays) final population structure
    - FREQUENCY : (list of dicts) Dictionary containing the frequency of each allele over time for each subpopulation
    """
    # I - INITIALIZATION
    q = 1 - p
    generations = 0
    FREQUENCY = []  # List to store frequencies over time for each subpopulation
    # Initialize population
    population = np.random.choice(['A', 'B'], size=N, p=[p, q])
    np.random.shuffle(population)
    POPULATION = Create_Subpop(population, struct)

    # Initialize frequencies for each subpopulation
    for pop in range(len(POPULATION)):
        freq = {"A": [p], "B": [q]}
        N_pop = len(POPULATION[pop])
        
        count_A = np.count_nonzero(POPULATION[pop] == 'A')
        count_B = np.count_nonzero(POPULATION[pop] == 'B')
        p = count_A / N_pop
        q = count_B / N_pop
        
        freq["A"][-1] = p
        freq["B"][-1] = q
        
        FREQUENCY.append(freq)

    # II - SIMULATION OVER TIME
    while True:
        generations += 1
        POPULATION = Migration(POPULATION, migration_rate)
        for pop in range(struct):
            N_pop = len(POPULATION[pop])
            # Calculate current allele frequencies
            count_A = np.count_nonzero(POPULATION[pop] == 'A')
            count_B = np.count_nonzero(POPULATION[pop] == 'B')
        
            p = count_A / N_pop
            q = count_B / N_pop
            
            FREQUENCY[pop]["A"].append(p)
            FREQUENCY[pop]["B"].append(q)
            
            # Generate next generation
            new_population = np.random.choice(['A', 'B'], size=N_pop, p=[p, q])
            np.random.shuffle(new_population)
            POPULATION[pop] = new_population
        
        # Check if the same allele is fixed in all subpopulations (either A or B)
        
        if all_sublists_equal(POPULATION):
            break
    return POPULATION, FREQUENCY, generations


# In[46]:


N, p, struct,migration_rate = 400, 0.1, 10, 0.1


# In[50]:


population, frequencies, generation = Simulate_Population_Structure_With_Migration(N, p, struct,migration_rate)


# In[54]:


for ele in frequencies: 
    plt.plot(ele["A"])
plt.xlabel("generations")
plt.ylabel("frequencies")
plt.show()


# In[ ]:




