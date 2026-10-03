from sympy import sqrt, Matrix, eye
from sympy.physics.quantum import TensorProduct, InnerProduct, Dagger, Ket
from sympy.physics.quantum.cg import CG
from collections import namedtuple
from descricao import Descricao

class Representacao:

    def __init__(self, conj_spins):

        self.desc = Descricao(conj_spins)
    
    def SpinZ(self, ind_spin):

        ests = self.desc.BaseSpin(ind_spin).estados
               
        repr_base = Matrix([
            [est2.m*InnerProduct(Dagger(est1), est2).doit() for est2 in ests] 
            for est1 in ests
        ])
        
        return self.Expandir(repr_base, ind_spin)
 
    def Ladder(self, ind_spin):

        ests = self.desc.BaseSpin(ind_spin).estados

        repr_ld_up = Matrix([
            [
                sqrt(est2.j*(est2.j + 1) - est2.m*(est2.m + 1))*
                InnerProduct(Dagger(est1),(ests + [Ket('inexist')])[col-1]).doit() 
                for col, est2 in enumerate(ests)
            ] 
            for est1 in ests
        ])
         
        repr_ld_down = Matrix([
            [
                sqrt(est2.j*(est2.j + 1) - est2.m*(est2.m - 1))*
                InnerProduct(Dagger(est1),(ests + [Ket('inexist')])[col+1]).doit() 
                for col, est2 in enumerate(ests)
            ] 
            for est1 in ests
        ])

        ladder_up = self.Expandir(repr_ld_up, ind_spin)
        ladder_down = self.Expandir(repr_ld_down, ind_spin)

        Operadores = namedtuple("Ladder", ["Up", "Down"])
        return Operadores(Up=ladder_up, Down=ladder_down)
    
    def Expandir(self, repr_base, ind_spin):

        ind_id = 2 if ind_spin == 1 else 1
        identidade = eye(self.desc.BaseSpin(ind_id).dim)
        lista_matrizes = [repr_base, identidade] if ind_spin==1 else [identidade, repr_base]
        
        return TensorProduct(*lista_matrizes)

    def Diagonalizar(self, repr_op):

        MatrizTransf = [] #Inicializando matriz mudança de base

        for est_ba in self.desc.BaseAcoplada().estados: #Esse laço constroi as linhas da matriz mudança de base. Cada linha é representada por um estado acoplado

            lin_coef_CG = [] #Inicializando linha da matriz mudança de base
            spin_total, proj_total = est_ba.j, est_ba.m #Números quânticos do estado acoplado

            for est_bl in self.desc.BaseLocal().estados: #Esse laço constroi as colunas da matriz mudança de base. Cada coluna é representada por um estado local

                spin1, proj1 = est_bl.args[0].j, est_bl.args[0].m #Números quânticos do estado do spin 1
                spin2, proj2 = est_bl.args[1].j, est_bl.args[1].m #Números quânticos do estado do spin 2

                coef_CG = CG(j1=spin1, m1=proj1, j2=spin2, m2=proj2, j3=spin_total, m3=proj_total).doit() #Coeficiente de Clebsch-Gordan
                lin_coef_CG.append(coef_CG) #Adicionando o coeficiente na respectiva linha
     
            MatrizTransf.append(lin_coef_CG) #Adicionando a linha na matriz

        repr_op_diag = Matrix(MatrizTransf)*repr_op*Matrix(MatrizTransf).transpose()

        return repr_op_diag
