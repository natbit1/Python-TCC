from sympy import Mul, Pow, Matrix
from sympy.physics.quantum.spin import JzKet
from sympy.physics.quantum import TensorProduct
from collections import namedtuple
import numpy as np

class Descricao:
 
    def __init__(self, conj_spins):
 
        self.lista_spins = conj_spins
        self.Dados = namedtuple("Dados", ["estados", "dim"])
 
    def BaseSpin(self, ind_spin): #Esse método fornece a base de um determinado spin do sistema

        base_spin = []
        
        for m in np.arange(self.lista_spins[ind_spin-1], -self.lista_spins[ind_spin-1]-1, -1):

            ket = JzKet(self.lista_spins[ind_spin-1], m)
            base_spin.append(ket)

        return self.Dados(estados = base_spin, dim = 2*self.lista_spins[ind_spin-1] + 1)

    def BaseLocal(self): #Esse método fornece a base local do sistema

        #Fazendo o produto tensorial entre as matrizes dos kets que compoem a base dos spins. A matriz resultante é composta pelos estados produto (base local)

        base_local = sum(TensorProduct(Matrix(self.BaseSpin(1).estados), Matrix(self.BaseSpin(2).estados)).tolist(), [])

        #Esse laço posiciona os kets de cada elemento da matriz na ordem correta 

        for i, ket in enumerate(base_local): 
            
            args_ket = [arg.args[1]*[arg.args[0]] if isinstance(arg, Pow) else [arg] for arg in ket.args] if not isinstance(ket, Pow) else [ket.args[1]*[ket.args[0]]]
            base_local[i] = Mul(*reversed(sum(args_ket, [])), evaluate=False)

        return self.Dados(estados = base_local, dim = self.BaseSpin(1).dim*self.BaseSpin(2).dim)

    def BaseAcoplada(self): #Esse método fornece a base acoplada do sistema
        
        base_acoplada = []

        for s in np.arange(sum(self.lista_spins), abs(self.lista_spins[0] - self.lista_spins[1])-1,-1):

            for m in np.arange(s,-s-1,-1):

                #comb_kets_bl = sum(Mul(CG(j1=base_local[n].args[0].j, m1=base_local[n].args[0].m, j2=base_local[n].args[1].j, m2=base_local[n].args[1].m, j3=s, m3=m).doit(), base_local[n], evaluate=False) for n in range(len(base_local)))
                ket = JzKet(s,m)
                base_acoplada.append(ket)

        return self.Dados(estados = base_acoplada, dim = self.BaseLocal().dim)