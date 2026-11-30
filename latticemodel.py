import numpy as np
import random

def calculate_energy(L,x,V):
    energy = 0
    for row in range(L):
        for col in range(L):
            c = contacts(row, col, L)
            for contact in random.sample(c, k=len(c)):
                energy += x[row, col] @ V @ x[contact[0], contact[1]]
    return energy

def simulate(L,T,x,V, n_frames):
    energies = np.zeros(n_frames)
    energies[0] = calculate_energy(L,x,V)
    flat_states = np.zeros((L*L,n_frames), dtype=int)
    for i in range(n_frames):
        items = x.reshape(-1, 3)
        flat_states[:, i] = np.argmax(items, axis=1)
        if i<n_frames-1:
            energies[i+1] = energies[i]+simulationstep(L, T, x, V)
    return flat_states, energies

def nn(row, col, L):
    result = [[row + 1, col], [row - 1, col]]

    if (row+col) % 2 == 1:
        result.append([row, col - 1])
    elif (row+col) % 2 == 0:
        result.append([row, col + 1])

    result = [
        coord for coord in result
        if 0 <= coord[0] < L and 0 <= coord[1] < L
    ]
    return result

def makehoneycombgrid(L):
    grid = np.zeros((L,L,2), dtype=float)
    for row in range(L):
        for col in range(L):
            if row%2==0:
                prev = -1.5
                if col>0:
                    prev = grid[row, col-1][1]
                if col%2==1:
                    grid[row, col] = [row*np.sqrt(3)/2, 1+prev]
                if col%2==0:
                    grid[row, col] = [row*np.sqrt(3)/2, 2+prev]
            if row%2==1:
                prev = -1
                if col>0:
                    prev = grid[row, col-1][1]
                if col%2==1:
                    grid[row, col] = [row*np.sqrt(3)/2, 2+prev]
                if col%2==0:
                    grid[row, col] = [row*np.sqrt(3)/2, 1+prev]
    return grid


def contacts(row,col,L):
    result = []
    if row%2 ==1:
        if col%2 == 1:
            result.append([row,col+1])
        else:
            result.append([row+1,col])
            result.append([row-1,col])
    if row%2 ==0:
        if col%2 == 1:
            result.append([row + 1, col])
            result.append([row - 1, col])
        else:
            result.append([row,col+1])

    result = [
    coord for coord in result
    if 0 <= coord[0] < L and 0 <= coord[1] < L
    ]
    return result

def switchingpenalty(L, x, row, col, contact,T,V):
    penalty = 0
    for neighbor in [n for n in nn(row, col, L) if n!=contact]:
        penalty -= x[row, col] @ V @ x[neighbor[0], neighbor[1]]
        penalty += x[contact[0], contact[1]] @ V @ x[neighbor[0], neighbor[1]]
    for neighbor in [n for n in nn(contact[0], contact[1], L) if n!=[row,col]]:
        penalty += x[row, col] @ V @ x[neighbor[0], neighbor[1]]
        penalty -= x[contact[0], contact[1]] @ V @ x[neighbor[0], neighbor[1]]
    penalty = penalty / T

    return penalty

def simulationstep(L,T,x,V):
    energychange = 0
    for row in range(L):
        for col in range(L):
            c = contacts(row, col, L)
            for contact in random.sample(c, k=len(c)):
                penalty = switchingpenalty(L,x,row,col,contact,T,V)
                A = min(np.min(np.exp(-penalty)), 1.0)
                if random.random()  <= A:
                    temp = x[contact[0], contact[1]].copy()
                    x[contact[0], contact[1]] = x[row, col]
                    x[row,col] = temp
                    energychange += penalty
                    continue
    return energychange