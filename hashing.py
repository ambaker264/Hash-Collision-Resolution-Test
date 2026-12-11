import sys, time, random, math
import matplotlib.pyplot as plot
import matplotlib.axes
from pathlib import Path
import numpy as np
from sympy import randprime

#setup code
random.seed(1)
np.random.seed(1)

NUM_REPS = 2 #please keep this small

TABLE_SIZES = np.zeros(17, dtype=int)
for i in range(4,21):
    TABLE_SIZES[i - 4] = 2**i


LOAD_FACTORS = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
WORD_SIZE = 64
MAX_INTEGER = 2**WORD_SIZE - 1
MULT_FACTOR = random.randint(0, MAX_INTEGER)
PRIME_FOR_DOUBLE = randprime(MAX_INTEGER, MAX_INTEGER * 4)
RAND_A = random.randint(1, PRIME_FOR_DOUBLE)
RAND_B = random.randint(0, PRIME_FOR_DOUBLE)

TEST_SIZE = 50000

if MULT_FACTOR % 2 == 0:
    MULT_FACTOR = MULT_FACTOR - 1
MULT_FACTOR = np.uint64(MULT_FACTOR)

displacement = 0

#returns the index to insert at
def linear_probe(hash: int, hash_array: np.array) -> int:
    global displacement

    out_hash = int(hash)

    while(int(hash_array[out_hash % len(hash_array)]) == 1):
        out_hash += 1
        displacement += 1


   
    return out_hash % len(hash_array)

def double_hash(hash: int, hash_array: np.array, key: int) -> int:
    global displacement


    hash_at = hash

    second_hash = ((RAND_A * key) + RAND_B) % PRIME_FOR_DOUBLE

    #now, we make sure this value is odd
    if second_hash % 2 == 0:
        second_hash += 1

    while(int(hash_array[hash_at]) == 1):
        hash_at += second_hash
        hash_at = hash_at % len(hash_array)
        displacement += 1

    return hash_at

#multiply-shift hashing algorithm. we use linear probing if collision_res is false
#insert at hash if insert is true, otherwise no
def mult_shift(input: int, hash_array: np.array, collision_res: bool, insert: bool) -> np.array:

    #we set the word size with a constant - integers in python have no max, so we do it manually

    #h(k) = ak mod 2^<WORD_SIZE>

    #the array we are passed is the array we hash to


    array_size = len(hash_array)
    bit_shift = WORD_SIZE - math.ceil(math.log(array_size, 2))

    #the actual hash function. note that overflow handles our problems here - it does the modulo part
    with np.errstate(over='ignore'):
        hashed_value = (np.uint64(input)* MULT_FACTOR) >> (bit_shift)

    insert_at = hashed_value

    if hash_array[hashed_value] == 1: #slot taken
        if collision_res:
            insert_at = double_hash(int(hashed_value), hash_array, int(input)) #need the key for double hashing
        else:
            insert_at = linear_probe(hashed_value, hash_array)
    
    if insert:
        hash_array[insert_at] = 1 #mark as filled

    return hash_array


#returns the hash array with the specified table size, and collision resolution technique (true for double, false for linear probe)
def hash_input(input_values: np.array, table_size: int, collision_res: bool)->np.array:
    out = np.zeros(table_size)
    #if a value is zero, we assume it hasn't been hashed to yet.

    for in_val in input_values:
        out = mult_shift(in_val, out, collision_res, True)

    return out

#pass a hash array at the specified load factor and table size, will find average insertion time + avg number of displacements
def test_speed_displacement(hash_array: np.array, collision_res: bool)-> (int, float):
    global displacement

    displacement = 0

    sum_speed = 0.0
    sum_displacement = 0


    for num in range(TEST_SIZE):
        #now we test the speed and number of displacements on insertion, without actually inserting
        to_hash = random.randint(0, MAX_INTEGER)
        time_set = time.time()
        mult_shift(input=to_hash, hash_array=hash_array, collision_res=collision_res, insert=False)
        sum_speed += float(time.time() - time_set)
        sum_displacement += displacement
        displacement = 0

    return (float(sum_displacement) / float(TEST_SIZE), sum_speed / float(TEST_SIZE))

#runs the tests for a specific load factor across a variety of table sizes
def run_tests_with_alpha(load_factor: float) -> (np.array, np.array):

    results_double = np.zeros((2, len(TABLE_SIZES)), dtype=float)
    results_lin = np.zeros((2, len(TABLE_SIZES)), dtype=float)

    arrays_to_test = get_arrays_with_alpha(load_factor)

    for i in range(len(TABLE_SIZES)):
        #maybe think about this twice? do we run this part multiple times and get an average type of table? probably, but we can do it later
        lin_probing_table = hash_input(input_values=arrays_to_test[i], table_size=TABLE_SIZES[i], collision_res=False)
        double_hashing_table = hash_input(input_values=arrays_to_test[i], table_size=TABLE_SIZES[i], collision_res=True) 

        #now we actually test the tables
        results_double[0][i], results_double[1][i] = test_speed_displacement(double_hashing_table, False)
        results_lin[0][i], results_lin[1][i] = test_speed_displacement(lin_probing_table, True)

    return (results_double, results_lin)
       

def get_input_values_random(table_size: int, load_factor: float)->np.array:
    out = np.zeros(int(table_size * load_factor))
    for i in range(0,int(table_size * load_factor)):
        out[i] = random.randint(1, MAX_INTEGER)
    return out

def gen_input_values_random():
    for size in TABLE_SIZES:
        for load in LOAD_FACTORS:
            input_values = get_input_values_random(size, load)
            #we know the file name is the same since we apply the same rounding ops
            with open("input_files/input_size_"+str(int(size*load))+"_Alpha_"+ str(load) +"_random.txt", "w", encoding="utf-8") as file:
                for val in input_values:
                    file.write(str(val) + " ")

def translate_input_from_file(file_name: str) -> np.array:
    with open(file_name, "r") as file:
        out = [int(float(s)) for s in file.read().split()]
    return out

def get_arrays_with_alpha(alpha: float) -> list:
    out = [] #empty list
    folder_path = Path('./input_files')
    for table_size in TABLE_SIZES: #ensures our order is correct
        for file_path in folder_path.glob('input_size_'+ str(int(table_size*alpha)) + '_Alpha_' + str(alpha) + '_random.txt'):
            out.append(translate_input_from_file(file_path))
    return out

def plot_results(load_factor: float, results_lin: np.array, results_double: np.array, repetition: int):

    plot.plot(TABLE_SIZES, results_lin[0], color="Red") 
    plot.plot(TABLE_SIZES,  results_double[0], color="Blue")
    plot.xlabel("Table Size")
    plot.ylabel("Average Insertion Time (Seconds)")
    plot.title("Linear Probing(R) vs. Double Hashing(B); Load Factor: " + str(load_factor))
    plot.xscale("log")

    plot.savefig("rep"+str(repetition)+"load_factor_"+ str(load_factor) + "_time_comparison.png")

    plot.close()

    #now we do displacement

    plot.plot(TABLE_SIZES, results_lin[1], color="Red") 
    plot.plot(TABLE_SIZES,  results_double[1], color="Blue")
    plot.xlabel("Table Size")
    plot.ylabel("Average Probe Length")
    plot.title("Linear Probing(R) vs. Double Hashing(B); Load Factor: " + str(load_factor))
    plot.xscale("log")
    plot.savefig("rep"+str(repetition)+"load_factor_"+ str(load_factor) + "_displacement_comparison.png")

    plot.close()
    return

def plot_load_factor_x(table_size: int, table_size_idx: int, related_to_load:list, repetition: int):


    #need to transform data into lists we can use

    lin_arr = np.zeros(len(LOAD_FACTORS), dtype=float)
    double_arr = np.zeros(len(LOAD_FACTORS), dtype=float)

    for i in range(len(LOAD_FACTORS)):
        lin_arr[i] = related_to_load[i][1][1][table_size_idx]
        double_arr[i] = related_to_load[i][0][1][table_size_idx] #load factor, collision res, time, table size


    plot.plot(LOAD_FACTORS, lin_arr, color="Red") 
    plot.plot(LOAD_FACTORS, double_arr, color="Blue")
    plot.xlabel("Load Factor")
    plot.ylabel("Average Insertion Time (Seconds)")
    plot.title("Linear Probing(R) vs. Double Hashing(B); Table Size: " + str(table_size))

    plot.savefig("rep"+str(repetition)+"table_size_"+ str(table_size) + "_time_comparison.png")

    plot.close()

    #now we do displacement

    for i in range(len(LOAD_FACTORS)):
        lin_arr[i] = related_to_load[i][1][0][table_size_idx]
        double_arr[i] = related_to_load[i][0][0][table_size_idx] #load factor, collision res, displacement, table size

    plot.plot(LOAD_FACTORS, lin_arr, color="Red") 
    plot.plot(LOAD_FACTORS,  double_arr, color="Blue")
    plot.xlabel("Load Factor")
    plot.ylabel("Average Probe Length")
    plot.title("Linear Probing(R) vs. Double Hashing(B); Table Size: " + str(table_size))
    plot.savefig("rep"+str(repetition)+"table_size_"+ str(table_size) + "_displacement_comparison.png")

    plot.close()
    return



def theo_function(load_factor: float) -> float:



    lin_probe = 0.5*(1.0+(1.0/(1.0-load_factor)))
    double_hash = (1.0 / load_factor)*math.log(1.0/(1.0-load_factor))

    return lin_probe - double_hash

def plot_theoretical():
    to_plot = np.zeros((2, 100), dtype=float)
    iterate = np.linspace(0.1, 0.99, 100)
    for num in range(0,100):
        to_plot[0][num] = iterate[num]
        to_plot[1][num] = theo_function(iterate[num])

    plot.plot(to_plot[0], to_plot[1])

    plot.xlabel("Load Factor")
    plot.ylabel("Expected Difference in Probe Length")
    plot.title("Expected Linear Probing Probe Length\nMinus Expected Double Hashing Probe Length")

    plot.savefig("theoretical_plot.png")

    return 


#------------------DRIVER CODE----------------------------

plot_theoretical()

for repetition in range(NUM_REPS):
    #gen_input_values_random()
    relate_to_alpha = []
    for load in LOAD_FACTORS:
        res_d, res_l = run_tests_with_alpha(load)
        relate_to_alpha.append((res_d, res_l))
        plot_results(repetition=repetition, load_factor=load, results_lin=res_l, results_double=res_d)
    

    for i in range(len(TABLE_SIZES)):
        plot_load_factor_x(repetition=repetition, table_size=TABLE_SIZES[i], related_to_load=relate_to_alpha, table_size_idx=i)




