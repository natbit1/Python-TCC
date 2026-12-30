from sympy import Rational, I, exp, diff, Eq, limit, Mul, Number, expand
from collections import namedtuple
from expressoes import Expressoes
from representacao import Representacao
import sympy as sp
import sympy as smp

class Sistema:

    def __init__(self, conj_spins, bool_sinal_J, int_inter_abs):

        self.spins = conj_spins #Conjunto de spins
        self.bool_sinal_J = bool_sinal_J #Sinal de J
        self.int_inter_abs = int_inter_abs #Conjunto das interações
        self.expr = Expressoes() #Criando instância da classe Expressoes

        #Definindo argumentos dos símbolos
        
        self.args_const_1 = {'real': True, #real = True
                             'constant': True, #constant = True
                             'positive': True} #positive = True
        self.args_const_2 = {'integer': True, #integer = True
                             'constant': True, #constant = True
                             'positive': True} #positive = True
        self.args_var_indep = {'real': True, #real = True
                               'constant': False, #constant = False
                               'positive': True} #positive = True
        self.args_var_dep = {'real': True, #real = True
                             'constant': False} #constant = False

        #Definindo variáveis básicas

        self.kB = self.expr.CriarSimb([10, self.args_const_1]) #Constante de Boltzmann
        self.J = self.expr.CriarSimb([11, {'real': True, #real = True 
                                           'constant': True, #constant = True
                                           ['negative', 'positive'][self.bool_sinal_J]: True}]) #positive = True ou #negative = True
        self.T = self.expr.CriarSimb([12, self.args_var_indep]) #Temperatura
        self.β = self.expr.CriarSimb([13, self.args_var_indep]) #Fator β = 1/(kB*T)
        self.fator_beta = 1/(self.kB*self.T) #Fator beta
        self.nova_var = 1/(abs(self.J)*self.fator_beta) #Nova variável
        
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
        soma_op_lev = S1p_bl + S2p_bl #Soma dos operadores de levantamento dos spins
        soma_op_aba = S1n_bl + S2n_bl #Soma dos operadores de abaixamento dos spins

        #Fazendo a Representação dos operadores para a base acoplada

        prod_comp_z_ba = repr.Diagonalizar(prod_comp_z) #Diagonalizando o produto S1z*S2z 
        comb_ops_ba = repr.Diagonalizar(prod_desenv) #Diagonalizando o produto S1*S2
        self.Sz = repr.Diagonalizar(soma_comp_z) #Diagonalizando a componente Sz
        Sp_ba = repr.Diagonalizar(soma_op_lev) #Diagonalizando o operador de levantamento
        Sn_ba = repr.Diagonalizar(soma_op_aba) #Diagonalizando o operador de abaixamento
        
        #Calculando o operador S² na base acoplada

        self.Sq_ba = Sp_ba*Sn_ba + self.Sz**2 - self.Sz

        #Hamiltoniano das interações

        H_hei = -self.J*comb_ops_ba #Hamiltoniano de Heisenberg
        H_zmn = self.int_inter_abs[0]*self.J*self.Sz #Hamiltoniano de Zeeman
        H_dip = self.int_inter_abs[1]*self.J*(prod_comp_z_ba - smp.Rational(1,3)*comb_ops_ba) #Hamiltoniano dipolar axial

        #Lista dos hamiltonianos das interações:
  
        return H_hei + H_zmn + H_dip

    def FuncaoParticao(self, var):

        Z = self.expr.CriarSimb([15, self.args_var_dep]) #Função de partição

        H = self.Hamiltoniano() #Hamiltoniano total
        exp_H = exp(-self.β*H) #Matriz exponencial do Hamiltoniano
        Fp = (exp_H.trace()).subs(self.β, var) #Função de partição canônica para um sistema de N dímeros desacoplados

        formato = namedtuple("formato", ["exprlatex", "func"])
        
        return formato(exprlatex = (Z, sp.latex(Fp)), func = Fp)

    def Propriedades(self, ind): #ESSE MÉTODO CALCULA AS PROPRIEDADES MAGNÉTICAS E TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO

        #Criando símbolos

        U = self.expr.CriarSimb([0, self.args_var_dep]) #Energia interna
        S = self.expr.CriarSimb([1, self.args_var_dep]) #Entropia
        F = self.expr.CriarSimb([2, self.args_var_dep]) #Energia livre de Helmholtz
        c = self.expr.CriarSimb([3, self.args_var_dep]) #Calor específico
        M = self.expr.CriarSimb([4, self.args_var_dep]) #Magnetização
        χ = self.expr.CriarSimb([5, self.args_var_dep]) #Susceptibilidade magnética
        N = self.expr.CriarSimb([6, self.args_const_2]) #Número de dímeros
        μ0 = self.expr.CriarSimb([7, self.args_const_1]) #Momento magnético de spin
        g = self.expr.CriarSimb([8, self.args_const_1]) #Constante giromagnética
        μB = self.expr.CriarSimb([9, self.args_const_1]) #Magneton de Bohr
        x = self.expr.CriarSimb([14, self.args_var_indep]) #x = kB*T/J

        #Função de partição canônica

        H = self.Hamiltoniano() #Hamiltoniano total
        exp_H = exp(-self.β*H) #Matriz exponencial do Hamiltoniano
        Fp = self.FuncaoParticao(self.β).func #Função de partição canônica para um sistema de N dímeros desacoplados

        #Média e variância dos momentos magnéticos

        ρ = exp_H/Fp #Matriz densidade
        µz = -g*μB*self.Sz #Representação matricial do momento magnético dos spins na direção z
        m = (µz*ρ).trace() #Média térmica dos momentos magnéticos
        mq = (self.Sq_ba*ρ).trace() #Média térmica do quadrado dos momentos magnéticos

        #Propriedades termodinâmicas e magnéticas
 
        Ei = N*(H*ρ).trace() #Energia interna reduzida
        En = -N*self.kB*(ρ*ρ.log()).trace() #Entropia reduzida
        Eh = Ei - En/(self.kB*self.β) #Energia livre de Helmholtz reduzida
        Ce = -self.β*diff(En, self.β) #Calor específico
        Ma = N*m #Magnetização reduzida
        Sm = smp.Rational(1, 3)*μ0*N*(g*μB)**2*self.β*mq #Susceptibilidade magnética reduzida

        simb, expr = list(zip([U, S, F, c, M, χ], [Ei, En, Eh, Ce, Ma, Sm]))[ind] #Símbolo e expressão

        expr_latex_form = self.expr.FormatExpr(expr, self.fator_beta).latex #expressão em formato latex
        func_sympy_form = self.expr.FormatExpr(expr, 1/(abs(self.J)*x)).sympy #expressão em formato sympy

        fator1 = self.expr.FiltrarArgs(expand(func_sympy_form.args[0]), {Number: ()}, Mul).expr
        if abs(fator1) == 1: fator1 = 1

        fator2 = self.expr.FiltrarArgs(func_sympy_form.args[1], {x: ()}, Mul).expr
        sinal = -1 if fator2 != 1 and not self.bool_sinal_J else 1

        eq = Eq(self.expr.AgruparPotencias(((simb*fator1/fator2)/func_sympy_form.args[0]).subs(x, self.nova_var)).sympy, 
                sinal*fator1*func_sympy_form.args[1]/fator2)

        formato = namedtuple("formato", ["exprlatex", "func"])

        return formato(exprlatex = (simb, expr_latex_form), func = (eq, x, self.nova_var))
