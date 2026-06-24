import numpy as np
import matplotlib.pyplot as plt
from qutip import *

#defining parameters
num_steps = 100  # number of simulation steps
time = np.linspace(0,3,num_steps)
temperature = np.linspace(0,1,10) # normalize where T ranges from 0 to 1

#system operators
sigma_x = sigmax()
sigma_y = sigmay()
sigma_z = sigmaz()
identity = qeye(2)

#initial state (|00> + |11>)

psi_0 = (tensor(basis(2,0),basis(2,0))+ tensor(basis(2,1),basis(2,1))).unit()

#Lindbald noise operators (temperatutre dependent rates)
def amplitude_damping_rate(T):
    return 0.1 + 0.9*T

def dephasing_rate(T):
    return 0.05 + 0.9*T



def main():
    ent_list = []
    con_list = []
    for _ in temperature:
        
        #Amplitude damping operator
        gamma_ad = amplitude_damping_rate(_)
        amplitude_damping_ops = [np.sqrt(gamma_ad)*destroy(2)]
        
        #Dephasing operator
        gamma_dp = dephasing_rate(_)
        dephasing_ops = [np.sqrt(gamma_dp)*sigma_z]
        
        #combine operators for two qubits
        c_ops = [tensor(op,identity) for op in amplitude_damping_ops + dephasing_ops]
        c_ops += [tensor(op,identity) for op in amplitude_damping_ops + dephasing_ops]
        
        #solving the master equation
        J =1
        H = J * (tensor(sigma_x, sigma_x) + tensor(sigma_y, sigma_y) + tensor(sigma_z, sigma_z))
        result = mesolve(H, rho0=psi_0, tlist=time, c_ops=c_ops, options=Options(nsteps=10000))
        
        #calculate concurrence over time
        #entenglement = [entropy_vn(rho,2) for rho in result.states]
        concurrences = [concurrence(rho) for rho in result.states]
        #ent_list.append(entenglement)
        con_list.append(concurrences)
        #print(len(con_list))

    #figure,axis = plt.subplots(1,2)
    for _ in range (1,len(con_list)):
        
        plt.plot(time,con_list[_],label = 'T %s'%_)
        plt.title("von-neumann entropy with temperature")


    plt.legend()
    plt.grid(True)
    plt.xlabel("time")
    plt.ylabel("concurrence")
    plt.savefig("concurrence.png")
    plt.show()
    
main()

