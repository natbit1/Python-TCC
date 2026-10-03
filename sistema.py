from sympy import Rational, I, exp, diff, Eq, limit
from collections import namedtuple
from expressoes import Expressoes
from representacao import Representacao
import sympy as smp

class Sistema:

    def __init__(self, conj_spins, bool_sinal_J, int_inter_abs):

        self.spins = conj_spins #Conjunto de spins
        self.bool_sinal_J = bool_sinal_J #Sinal de J
        self.int_inter_abs = int_inter_abs #Conjunto das interações
        self.expr = Expressoes() #Criando instância da classe Expressoes

        self.J = self.expr.CriarSimb([11, {'real': True, #real = True 
                                           'constant': True, #constant = True
                                           ['negative', 'positive'][self.bool_sinal_J]: True}]) #positive = True ou #negative = True

    def Hamiltoniano(self): #ESSA FUNÇÃO CALCULA O HAMILTONIANO DO SISTEMA NA BASE ACOPLADA

        #Construindo a representação dos operadores de spin na base local {|s1,m1,s2,m2>}

        repr = Representacao(self.spins)

        S1z_bl = repr.SpinZ(1) #componente z de S1 na base local
        S2z_bl = repr.SpinZ(2) #componente z de S2 na base local
        S1p_bl = repr.Ladder(1).Up #operador de levantamento do spin 1 na base local
        S2p_bl = repr.Ladder(2).Up #operador de levantamento do spin 2 na base local
        S1n_bl = repr.Ladder(1).Down #operador de abaixamento do spin 1 na base local
        S2n_bl = repr.Ladder(2).Down #operador de abaixamento do spin 2 na base local
        S1x_bl = Rational(1/2)*(S1p_bl + S1n_bl) #componente x de S1 na base local
        S2x_bl = Rational(1/2)*(S2p_bl + S2n_bl) #componente x de S2 na base local
        S1y_bl = -I*Rational(1/2)*(S1p_bl - S1n_bl) #componente y de S1 na base local
        S2y_bl = -I*Rational(1/2)*(S2p_bl - S2n_bl) #componente y de S2 na base local

        #Combinando as componentes dos spins

        soma_comp_z = S1z_bl+S2z_bl #soma das componentes z
        prod_comp_z = S1z_bl*S2z_bl #produto das componentes z
        prod_desenv = S1x_bl*S2x_bl + S1y_bl*S2y_bl + prod_comp_z #desenvolvimento do produto S1*S2 

        #Fazendo a Representação dos operadores para a base acoplada

        prod_comp_z_ba = repr.Diagonalizar(prod_comp_z) #Diagonalizando o produto S1z*S2z 
        comb_ops_ba = repr.Diagonalizar(prod_desenv) #Diagonalizando o produto S1*S2
        self.Sz = repr.Diagonalizar(soma_comp_z) #Diagonalizando a componente Sz

        #Hamiltoniano das interações

        H_hei = -self.J*comb_ops_ba #Hamiltoniano de Heisenberg
        H_zmn = self.int_inter_abs[0]*self.J*self.Sz #Hamiltoniano de Zeeman
        H_dip = self.int_inter_abs[1]*self.J*(prod_comp_z_ba - smp.Rational(1,3)*comb_ops_ba) #Hamiltoniano dipolar axial

        #Lista dos hamiltonianos das interações:
  
        return H_hei + H_zmn + H_dip

    def Propriedades(self, ind): #ESSE MÉTODO CALCULA AS PROPRIEDADES MAGNÉTICAS E TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO

        #Definindo argumentos dos símbolos

        args_const_1 = {'real': True, #real = True
                        'constant': True, #constant = True
                        'positive': True} #positive = True
        args_const_2 = {'integer': True, #integer = True
                        'constant': True, #constant = True
                        'positive': True} #positive = True
        args_var_indep = {'real': True, #real = True
                          'constant': False, #constant = False
                          'positive': True} #positive = True
        args_var_dep = {'real': True, #real = True
                        'constant': False} #constant = False

        #Criando símbolos

        U = self.expr.CriarSimb([0, args_var_dep]) #Energia interna
        S = self.expr.CriarSimb([1, args_var_dep]) #Entropia
        F = self.expr.CriarSimb([2, args_var_dep]) #Energia livre de Helmholtz
        c = self.expr.CriarSimb([3, args_var_dep]) #Calor específico
        M = self.expr.CriarSimb([4, args_var_dep]) #Magnetização
        χ = self.expr.CriarSimb([5, args_var_dep]) #Susceptibilidade magnética
        μ0 = self.expr.CriarSimb([6, args_const_1]) #Momento magnético de spin
        N = self.expr.CriarSimb([7, args_const_2]) #Número de dímeros
        g = self.expr.CriarSimb([8, args_const_1]) #Constante giromagnética
        μB = self.expr.CriarSimb([9, args_const_1]) #Magneton de Bohr
        kB = self.expr.CriarSimb([10, args_const_1]) #Constante de Boltzmann
        T = self.expr.CriarSimb([12, args_var_indep]) #Temperatura
        β = self.expr.CriarSimb([13, args_var_indep]) #Fator β = 1/(kB*T)
        x = self.expr.CriarSimb([14, args_var_indep]) #x = kB*T/J

        #Função de partição canônica

        H = self.Hamiltoniano() #Hamiltoniano total
        exp_H = exp(-β*H) #Matriz exponencial do Hamiltoniano
        Z = (exp_H.trace()) #Função de partição canônica para um sistema de N dímeros desacoplados

        #Média e variância dos momentos magnéticos

        ρ = exp_H/Z #Matriz densidade
        µz = -g*μB*self.Sz #Representação matricial do momento magnético dos spins na direção z

        #Propriedades termodinâmicas e magnéticas
 
        Ei = N*(H*ρ).trace() #Energia interna reduzida
        En = -N*kB*(ρ*ρ.log()).trace() #Entropia reduzida
        Eh = Ei - En/(kB*β) #Energia livre de Helmholtz reduzida
        Ce = -β*diff(En, β) #Calor específico
        Ma = (µz*ρ).trace() #Magnetização reduzida
        Sm = μ0*N*β*((µz**2*ρ).trace() - Ma**2) #Susceptibilidade magnética reduzida

        fator_beta = 1/(kB*T) #Fator beta
        nova_var = 1/(abs(self.J)*fator_beta) #Nova variável
        simb, expr = list(zip([U, S, F, c, M, χ], [Ei, En, Eh, Ce, Ma, Sm]))[ind] #Símbolo e expressão

        expr_latex_form = self.expr.FormatExpr(expr, fator_beta).latex #expressão em formato latex
        func_sympy_form = self.expr.FormatExpr(expr, 1/(abs(self.J)*x)).sympy #expressão em formato sympy

        eq = Eq(self.expr.AgruparPotencias(simb/func_sympy_form.args[0].subs(x, nova_var)).sympy, func_sympy_form.args[1])

        formato = namedtuple("formato", ["exprlatex", "func"])

        return formato(exprlatex = (simb, expr_latex_form), func = (eq, x, nova_var))
