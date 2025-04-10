#DETERMINAÇÃO DO COMPORTAMENTO MAGNÉTICO DE UM SISTEMA DE DÍMEROS DESACOPLADOS DE SPINS SUJEITOS À INTERAÇÃO DE TROCA + INTERAÇÃO DIPOLAR

#importando funções e bibliotecas

from sympy.physics.matrices import Matrix
from sympy.physics.quantum import TensorProduct, InnerProduct, Dagger, Ket
from sympy.physics.quantum.cg import CG
from sympy.physics.quantum.spin import JzKet
from sympy.core.containers import Tuple
from sympy import *
from tkinter import *
from tkinter import messagebox
from matplotlib import rcParams
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from collections import Counter, defaultdict, namedtuple
from itertools import combinations, chain
from matplotlib.figure import Figure
import matplotlib.pyplot as plt
import sympy as smp
import numpy as np
import sympy as sp
import matplotlib as mpl
import matplotlib.ticker as ticker
import matplotlib.gridspec as gridspec

#Escopo do programa

class Expressões:

    def __init__(self):

        self.simbols = {'Momento do magnético do spin': [r'S_{A}', r'\mu_{0}'], 
                        'Número de dímeros': [r'S_{B}', 'N'], 
                        'Constante giromagnética': [r'S_{C}', 'g'], 
                        'Momento do campo magnético': [r'S_{D}', r'\mu_{B}'], 
                        'Constante de troca': [r'S_{E}', 'J'], 
                        'Constante de Boltzmann': [r'S_{F}', r'k_{B}'],
                        'Fator de Boltzmann': [r'S_{G}', r'\beta'],
                        'Temperatura': [r'S_{H}', 'T'],
                        'Spin total': [r'S_{I}', r'S_{i}'],
                        'Componente do spin total': [r'S_{J}', r'm_{i}']}

    def CriarSimb(self, props_simb):

        assumptions = {

            'real': props_simb[1][0],
            'constant': props_simb[1][1],
            **({'positive': True} if props_simb[1][2] else {'negative': True}),
            'commutative': props_simb[1][3]
        }

        simb = Symbol(self.simbols[props_simb[0]][0], **assumptions)

        return simb
    
    def FormatArg(self, arg, lista_simbs_args_somas):

        for dict_simbs in lista_simbs_args_somas:

            lista_simb_args = list(dict_simbs.items())

            for simb_args in lista_simb_args: arg = arg.subs(simb_args[1], simb_args[0])

        return arg
    
    def ExtrairMult(self, expr):

        if expr.args: return float(expr.args[0])
        else: return 1

    def Fatorar(self, arg):

        if isinstance(arg, Add):
    
            terms = Add.make_args(arg)
            fator_comum = terms[0]

            for term in terms: fator_comum = gcd(fator_comum, term)

            if fator_comum.args: lista_args_fc = [arg_int for arg_int in fator_comum.args if (isinstance(arg_int, Pow) and not arg_int.base.args) or not arg_int.args]
            else: lista_args_fc = [fator_comum]

            fator_comum_simb = Mul(*lista_args_fc)

            if fator_comum!=1 and not any(isinstance(arg_int, Sum) for arg_int in fator_comum.args): 
                
                lista_arg_int_mod = [self.SimpPot(arg_int/fator_comum_simb) for arg_int in arg.args]
                arg_mod = Mul(Add(*lista_arg_int_mod, evaluate=False), fator_comum_simb, evaluate=False)

            else: arg_mod = arg

        else: arg_mod = self.SinalSum(arg)

        return arg_mod
    
    def SimpPot(self, arg):

        if isinstance(arg, Mul):

            arg = Mul(*arg.args, evaluate=True)
        
            if any(isinstance(arg_int, Pow) for arg_int in arg.args):
                
                lista_arg_pots = []
                pots = []

                for base, expo in arg.as_powers_dict().items():

                    if expo>0: lista_arg_pots = lista_arg_pots + [(base, expo)]
                    else: lista_arg_pots = lista_arg_pots + [(1/base, -expo)]

                dic_agrupado = defaultdict(list)
                
                for base, expo in lista_arg_pots: dic_agrupado[expo].append(base)
                lista_arg_pots = [(base, exp) for exp, base in dic_agrupado.items()] #Convertendo os itens do dicionário na lista de tuplas desejada

                for j in range(len(lista_arg_pots)):

                    prod_bases = Mul(*lista_arg_pots[j][0])
                    pots = pots + [Pow(prod_bases, lista_arg_pots[j][1], evaluate=lista_arg_pots[j][1]==1 or isinstance(prod_bases, Pow))]

                arg_mod = Mul(*pots, evaluate=False)

            else: arg_mod = arg

        else: arg_mod = arg

        return arg_mod
    
    def SepararArg(self, arg, lista_simbs_args_somas):

        arvore_args = self.ArvoreArgs(arg)
        lista_args = self.ListaArgs(self.ArvoreArgs(self.FormatArg(arg, lista_simbs_args_somas)))

        if isinstance(arg, Mul) and any(isinstance(arg_int_int, Pow) and arg_int_int.base.args and arg_int_int.exp.is_negative for arg_int_int in lista_args):

            lista_args_ints = [arg_int[0] for arg_int in arvore_args[1]]
            lista_args_simb = [arg_int for arg_int in lista_args_ints if not 'exp' in str(self.FormatArg(arg_int, lista_simbs_args_somas))]
            lista_args_sums = [arg_int for arg_int in lista_args_ints if 'exp' in str(self.FormatArg(arg_int, lista_simbs_args_somas))]

            if -1 in lista_args_simb and len(lista_args_simb)>1 or -1 not in lista_args_simb and len(lista_args_simb)>=1:

                arg_simb_pot = self.SimpPot(Mul(*lista_args_simb))

                if arg_simb_pot.args and not isinstance(arg_simb_pot, Pow):
                    
                    if not any(not(isinstance(arg_int, Pow) and arg_int.exp.is_negative) for arg_int in arg_simb_pot.args):

                        arg_simb_pot_ord = [arg_int for arg_int in arg_simb_pot.args]
                        args_simb = UnevaluatedExpr(Mul(*arg_simb_pot_ord))
                        
                    else: 

                        arg_simb_pot_ord = [UnevaluatedExpr(arg_int) if not arg_int.is_negative else arg_int for arg_int in arg_simb_pot.args]
                        args_simb = Mul(*arg_simb_pot_ord)

                else: 
                    
                    arg_simb_pot_ord = [UnevaluatedExpr(arg_simb_pot)]
                    args_simb = Mul(*arg_simb_pot_ord)

                args_sums = UnevaluatedExpr(Mul(*lista_args_sums))
                arg_mod = Mul(args_simb, args_sums)
                
            else: arg_mod = arg

        else: arg_mod = arg

        return arg_mod
    
    def OrdenarSoma(self, arg, ind):                                                                                                                                                           

        lista_args_cond = [arg_int for arg_int in arg.args if 'log' in str(arg_int) or str(arg_int)[0]=='-']
        lista_args_ncond = [arg_int for arg_int in arg.args if not ('log' in str(arg_int) or str(arg_int)[0]=='-')]
        lista_args_ints = lista_args_ncond + lista_args_cond
        dict_args_ints = {arg_int: self.CriarSimb(['A_{' + str(lista_args_ints.index(arg_int) + ind + 1) + '}', (True, True, True, True)]) for arg_int in lista_args_ints}

        for arg_int in arg.args: arg = arg.subs(arg_int, dict_args_ints[arg_int])

        arg_mod = [arg, dict_args_ints]

        return arg_mod
    
    def SinalSum(self, arg):

        if isinstance(arg, Sum):
            
            if isinstance(arg.args[0], Mul): lista_arg_int_soma = [arg_int for arg_int in arg.args[0].args]
            else: lista_arg_int_soma = [arg.args[0]]
            
            arg_mod = (1 - 2*(-1 in lista_arg_int_soma))*Sum(Mul(*lista_arg_int_soma[-1 in lista_arg_int_soma:]), arg.args[1])
            
        else: arg_mod = arg
        
        return arg_mod
    
    def Simplif(self, arg):

        if isinstance(arg, Mul):

            lista_args_soma = [arg_int for arg_int in arg.args if isinstance(arg_int, Add)]
            lista_simbs_mul = [arg_int for arg_int in arg.args if not isinstance(arg_int, Add)]

            if len(lista_args_soma)==1:

                lista_args_int_mod = [Mul(*lista_simbs_mul, arg_int_soma, evaluate=arg_int_soma==1) for arg_int_soma in lista_args_soma[0].args]
                arg_mod = Add(*lista_args_int_mod)

            else: arg_mod = arg
            
        else: arg_mod = arg

        return arg_mod
    
    def PotLog(self, arg):

        if isinstance(arg, log) and isinstance(arg.args[0], Pow): arg_mod = expand_log(arg, force=True)
        else: arg_mod = arg

        return arg_mod

    def ArvoreArgs(self, expr):

        if not isinstance(expr, Expr) or len(expr.args) == 0: return [expr]
        else:

            if isinstance(expr, Mul) and any(isinstance(arg, Mul) for arg in expr.args) and expr.args[-1]!=1:

                arg = expr
                lista_args = []
                
                while any(isinstance(arg_int, Mul) for arg_int in arg.args):

                    for arg_int in arg.args:

                        if isinstance(arg_int, Mul): arg = arg_int
                        else: lista_args = lista_args + [arg_int]

                lista_args = lista_args + list(arg.args)

            else: lista_args = list(expr.args)
                
            return [expr, [self.ArvoreArgs(arg) for arg in lista_args if type(arg)!=Tuple]]
        
    def ListaArgs(self, arvore_args):

        lista_args = []

        for el in arvore_args:

            if isinstance(el, list): lista_args.extend(self.ListaArgs(el))
            else: lista_args.append(el)

        return lista_args

    def AltArg(self, arg, arg_ant, arg_novo):

        if isinstance(arg, Add) and any(isinstance(arg_int, Pow) and not arg_int.exp.is_negative for arg_int in arg_ant.args):

            lista_args_soma = [arg_novo if arg==arg_ant else arg for arg in arg.args]
            arg_mod = Add(*lista_args_soma, evaluate=False)
            
        else: arg_mod = arg.subs(arg_ant, arg_novo)

        return arg_mod

    def ReescrevExpr3(self, lista_arg, lista_args_exts, args_ints_ants, list_num_args_soma, lista_simbs_args_somas, ciclo):

        lista_args_ints = lista_arg[1] #Lista de todos os argumentos da expressão lista_arg[0]
        lista_arg_int = lista_args_ints[0] #Lista do primeiro argumento da expressão lista_arg[0]

        if len(lista_arg_int)>1: #Se o primeiro argumento da expressão lista_arg[0] possuir argumentos internos

            args_ints_ants = args_ints_ants + [lista_arg_int[0]]
            lista_args_exts = lista_args_exts + [lista_arg] #A lista do argumento externo é armazenada para ser acessada depois
            return self.ReescrevExpr3(lista_arg_int, lista_args_exts, args_ints_ants, list_num_args_soma, lista_simbs_args_somas, ciclo) #E a função é chamada passando a lista do argumento como entrada
        
        else: #Se o primeiro argumento da expressão não possuir argumentos internos

            if not lista_arg_int[0].args: args_ints_ants = args_ints_ants + [lista_arg_int[0]]

            if ciclo==1:

                arg_log = self.PotLog(lista_args_ints.pop(0)[0])
                arg_sim = self.Simplif(arg_log)
                arg_fat = self.Fatorar(arg_sim)
                arg_pot = self.SimpPot(arg_fat)
                arg_mod = arg_pot
            
            else:

                argh = lista_args_ints.pop(0)[0]
                arg_sep = self.SepararArg(argh, lista_simbs_args_somas)

                if isinstance(arg_sep, Add) and ('log' in str(arg_sep) or str(arg_sep)[0]=='-'):

                    num_args_soma = list_num_args_soma.pop(0)
                    list_num_args_soma = list_num_args_soma + [len(arg_sep.args)]
                    arg_ord = self.OrdenarSoma(arg_sep, num_args_soma)
                    lista_simbs_args_somas = lista_simbs_args_somas + [arg_ord[1]]
                    arg_mod = arg_ord[0]

                else: arg_mod = arg_sep

            lista_arg[0] = self.AltArg(lista_arg[0], args_ints_ants.pop(-1), arg_mod)
        
            if not lista_args_ints:

                del(lista_arg[-1])
                
                if lista_args_exts: return self.ReescrevExpr3(lista_args_exts.pop(-1), lista_args_exts, args_ints_ants, list_num_args_soma, 
                                    lista_simbs_args_somas, ciclo)
                else: return [lista_arg[0], lista_simbs_args_somas]

            else: return self.ReescrevExpr3(lista_arg, lista_args_exts, args_ints_ants, list_num_args_soma, lista_simbs_args_somas, ciclo)

    def ReescrevExpr2(self, expr, ciclo):

        expr_eval = Mul(expr, 1, evaluate=False)
        lista_expr = self.ArvoreArgs(expr_eval)
        del(lista_expr[1][-1])
        lista_expr[0] = expr
        expr_mod = self.ReescrevExpr3(lista_expr, [], [lista_expr[0]], [0], [], ciclo)

        if ciclo==1: return self.ReescrevExpr2(expr_mod[0], 2)
        else: return expr_mod

    def ReescrevExpr(self, expr):

        expr_mod = self.ReescrevExpr2(expr, 1)
        return expr_mod

class Sistema:

    def __init__(self, conj_spins, bool_sinal_J, int_inter_abs):

        self.spins = conj_spins
        self.bool_sinal_J = bool_sinal_J
        self.int_inter_abs = int_inter_abs
        self.expr = Expressões()

    def Hamiltoniano(self): #ESSA FUNÇÃO CALCULA O HAMILTONIANO DO SISTEMA NA BASE ACOPLADA

        #Criando símbolo para a constante de troca

        J = self.expr.CriarSimb(['Constante de troca', (True, True, self.bool_sinal_J, True)]) #Constante de troca com real = True, constant = True, sinal = True, comutative = True

        #Construindo a representação dos operadores de spin na base local {|s1,m1,s2,m2>}

        repr = Representação(self.spins)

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

        H_hei = -J*comb_ops_ba #Hamiltoniano de Heisenberg
        H_zmn = self.int_inter_abs[0]*J*self.Sz #Hamiltoniano de Zeeman
        H_dip = self.int_inter_abs[1]*J*(prod_comp_z_ba - smp.Rational(1,3)*comb_ops_ba) #Hamiltoniano dipolar axial

        #Lista dos hamiltonianos das interações:

        return [H_hei] + ([H_zmn] if self.int_inter_abs[0] else []) + ([H_dip] if self.int_inter_abs[1] else [])

    def Propriedades(self): #ESSE MÉTODO CALCULA AS PROPRIEDADES MAGNÉTICAS E TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO

        #Criando símbolos

        const_bool = (True, True, True, True) #real = True, constant = True, sinal = True, comutative = True
        var_bool = (True, False, True, True) #real = True, constant = False, sinal = True, comutative = True

        g = self.expr.CriarSimb(['Constante giromagnética', const_bool]) #Constante giromagnética
        kB = self.expr.CriarSimb(['Constante de Boltzmann', const_bool]) #Constante de Boltzmann
        μB = self.expr.CriarSimb(['Momento do campo magnético', const_bool]) #Magneton de Bohr
        β = self.expr.CriarSimb(['Fator de Boltzmann', var_bool])  #Fator beta (β = 1/(kT))

        #Função de partição canônica

        H_inters = self.Hamiltoniano() #Hamiltonianos das interações
        H = sum(H_inters, zeros(*H_inters[0].shape)) #Hamiltoniano total
        exp_H = exp(-β*H) #Matriz exponencial do Hamiltoniano
        Z = exp_H.trace() #A função de partição canônica é o traço da exponencial do hamiltoniano

        #Média e variância dos momentos magnéticos

        P = exp_H/Z #Representação matricial das probabilidades
        µz = -g*μB*self.Sz #Representação matricial do momento magnético dos spins na direção z
        m_µ = (µz*P).trace() #Média dos momentos magnéticos
        m_µ2 = (µz**2*P).trace() #Média do quadrado dos momentos magnéticos
        V = m_µ2 - m_µ**2 #Variância dos momentos magnéticos

        #Propriedades termodinâmicas e magnéticas

        u = -diff(ln(Z), β)
        s = -kB*β**2*diff(ln(Z)/β, β)
        f = -ln(Z)/β
        c = kB*β**2*diff(ln(Z), β, 2)
        m = m_µ
        χ = β*V/Z

        return {'Energia interna': ('u', u), 
                'Entropia': ('s', s), 
                'Energia livre de Helmholtz': ('f', f), 
                'Calor especifico': ('c', c), 
                'Magnetização': ('m', m), 
                'Susceptibilidade magnética': (r'\chi', χ)}
        
    # def limite_propriedade(func_entrada, valor_limite): #ESSA FUNÇÃO CALCULA O LIMITE DE UMA FUNÇÃO DENSIDADE

    #     if func_entrada[0] == 'entropia_reduzida': func = func_entrada[1]/k
    #     elif func_entrada[0] == 'magnetizacao_reduzida': func = func_entrada[1]/(g*μB)
    #     elif func_entrada[0] == 'susceptibilidade_magnetica_reduzida': func = func_entrada[1]/(β*(g*μB)**2)
    #     else: func = func_entrada[1]

    #     lim_func = limit(func,β,valor_limite)

    #     return lim_func

class Descrição:
 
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
 
class Representação:

    def __init__(self, conj_spins):

        self.desc = Descrição(conj_spins)
    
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
    
        identidade = eye(self.desc.BaseSpin(ind_spin).dim)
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

class Resultados:

    def __init__(self, sistema):

        self.sistema = sistema
        self.H_inters = self.sistema.Hamiltoniano()
        self.lista_resultados = [['Hamiltoniano', 'Diagrama de energias'],['Equações', 'Gráficos']]
        self.format_expr = Expressões()
        self.base_acoplada = Descrição(self.sistema.spins).BaseAcoplada()
        
    def AjusteDiag(self): 

        #Parâmetros de ajuste do diagrama

        self.marg_hori_diag = 0.00 #Margem horizontal do diagrama
        self.marg_base_diag = 0.05 #Margem da base do diagrama
        self.marg_topo_diag = 0.05 #Margem da altura do diagrama
        self.min_x, self.max_x = 0, 10 #Limites de plotagem para o eixo x
        self.dif_x = self.max_x - self.min_x #Diferença entre os limites do eixo x
        self.lar_colunas = 0.15*self.dif_x #Largura das colunas
        self.esp_colunas = 1.1*self.lar_colunas #Espaçamento entre as colunas
        self.lar_lin_nivel = 8.0*self.lar_colunas/self.base_acoplada.dim #largura das linhas de energia em pontos
        self.tam_txt_nvl = 35*self.lar_colunas//self.base_acoplada.dim #Tamanho da fonte das labels de energia
        self.transp_fd_nvl = 0.7 #transparência do fundo do nível de energia
        self.cor_fd_nvl = '#010212' #cor do fundo de texto dos níveis
        self.mar_txt_nvl = 0.57*self.lar_colunas #Margem horizontal das labels de energia em relação às linhas de nível
        self.tam_txt_dif_ener = 35*self.lar_colunas//self.base_acoplada.dim #Tamanho da fonte das diferenças de energia
        self.transp_fd_dif_nvl = 0.00 #transparência do fundo da diferença de energia
        self.cor_fd_dif_nvl = '#010a1c' #cor do fundo de texto da diferença dos níveis
        self.mar_txt_lin_vert = 0.03*self.lar_colunas #Margem do texto das diferenças de energia em relação à linha vertical
        self.tam_txt_est = 35*self.lar_colunas//self.base_acoplada.dim  #Tamanho da fonte das labels dos estados
        self.cor_bd_fd_est = 'none' #cor da borda de fundo do texto
        self.transp_fd_est = 0.0 #transparência do fundo dos estados
        self.mar_txt_est = 0.005*(self.tam_txt_est**(0.5)) #Margem horizontal das labels de estados em relação às linhas de nível
        self.cor_texto_est = 'white' #cor do texto dos diagramas
        self.tam_fundo_txt = 0.5 #tamanho do fundo do texto
        self.lar_lin_trac = 0.5*self.esp_colunas #largura das linhas tracejadas
        self.cor_lin_trac = '#858585' #cor da linha tracejada
        self.tam_traço = 8.0*self.lar_lin_trac #Comprimento dos traços das linhas tracejadas 
        self.esp_traço = 6.0*self.lar_lin_trac #Espaçamento dos traços das linhas tracejadas
        self.lar_setas_vert = 0.07*self.lar_colunas #largura das linhas verticais
        self.cor_seta_vert = '#858585' #cor da linha vertical
        self.mar_seta_vert = 0.01 #Margem da setas de diferença de energia em relação às linhas de nível
        self.lar_ponta_seta = 0.015 #Largura da ponta das setas
        self.alt_ponta_seta = 0.025*self.lar_colunas #Altura da ponta das setas
        self.lar_lin_ind_en = 0.8*self.esp_colunas
        self.tam_trac_ind_en = 3.0*self.lar_lin_trac #Comprimento dos traços das linhas indicadoras de energia
        self.esp_trac_ind_en = 2.0*self.lar_lin_trac #Espaçamento dos traços das linhas indicadoras de energia

        #Cor das linhas de nível

        self.cor_lin_nvl = ['#bff4ff', #Heisenberg
                            '#ffbfbf', #Heisenberg + Zeeman
                            '#ffbfbf', #Heisenberg + Dipolar
                            '#bfffc2'] #Heisenberg + Dipolar + Zeeman
        
        #Cor da fonte das labels de energia

        self.cor_txt_nvl = ['#bff4ff', #Heisenberg
                            '#ffbfbf', #Heisenberg + Zeeman
                            '#ffbfbf', #Heisenberg + Dipolar
                            '#bfffc2'] #Heisenberg + Dipolar + Zeeman

        #Legenda das colunas

        self.legenda = [["H"], #Heisenberg
                        ["H + Z", #Heisenberg + Zeeman
                        "H + D"], #Heisenberg + Dipolar
                        ["H + D + Z"]] #Heisenberg + Dipolar + Zeeman

        self.tam_leg_cols = 15 #Tamanho dos rótulos das colunas de nível
        
        self.cor_leg_col = 'black'
        
        self.rely_leg_cols = 0.05 #Posição relativa y das legendas

        self.cor_fd_txt = '#707070' #cor do fundo do texto
        self.cor_fd_leg_col = 'white' #cor do fundo da legenda das colunas
        self.cor_bd_fd_est = 'none' #cor da borda de fundo do texto
        self.transp_fd_leg_col = 1.00 #transparência do fundo da legenda das colunas

    def AjusteExpr(self):

        self.marg_hori_H = 0.3 #Margem horizontal janela Hamiltoniano
        self.marg_base_H = 0.2 #Margem da base da janela Hamiltoniano
        self.marg_topo_H = 0.05 #Margem do topo da janela Hamiltoniano

        self.tam_texto_H = 90//self.base_acoplada.dim #Tamanho da fonte do Hamiltoniano
        self.cor_texto_H = 'white' #Cor da fonte do Hamiltoniano

        self.cor_fd_H = '#010212' #Cor do fundo do Hamiltoniano
        self.cor_bd_fd_H = 'none' #Cor da borda de fundo do Hamiltoniano
        self.transp_fd_H = 0.7 #Transparência do fundo do Hamiltoniano

        self.marg_hori_expr = 0.3 #Margem horizontal da janela das expressões matemáticas
        self.marg_base_expr = 0.2 #Margem da base da janela das expressões matemáticas
        self.marg_topo_expr = 0.05 #Margem do topo da janela das expressões matemáticas
        
        self.tam_texto_expr = 15 #Tamanho do texto das expressões
        
        self.cor_texto_expr = 'white' #Cor do texto das expressões

        self.cor_fd_expr = self.cor_fd_H
        self.cor_bd_fd_expr = self.cor_bd_fd_H
        self.transp_fd_expr = self.transp_fd_H

    def AjusteGraf(self):

        self.marg_hori_graf = 0.3
        self.marg_base_graf = 0.2
        self.marg_topo_graf = 0.05
        self.cor_curva_graf = '#f5ecab'
        self.cor_fundo_graf = '#707070'
        self.transp_fd_graf = 0.05

    def CombInters(self, ind): #ESSA FUNÇÃO RETORNA UMA LISTA CONTENDO OS NÍVEIS DE ENERGIA CORRESPONDENTES A CADA CONJUNTO DE INTERAÇÕES. CADA NÍVEL DE ENERGIA É A CHAVE (KEY) DE UM DICIONÁRIO ASSOCIADA AOS RESPECTIVOS ESTADOS (VALUE)
        
        comb_inters_nvl_key, comb_inters_est_key = [], []

        for i, comb in enumerate([list(combinations(self.H_inters[1:], r)) for r in range(len(self.H_inters[1:])+1)]):
            
            j = ind if len(self.H_inters[1:])==2 and i==1 else 0

            comb_inters = sorted(sum([self.H_inters[0]] + list(comb[j]), zeros(self.base_acoplada.dim)).diagonal())
            autval_autest = {}

            for ind_en, en in enumerate(comb_inters):

                if en in autval_autest: autval_autest[en].append(self.base_acoplada.estados[ind_en])
                else: autval_autest.update({en: [self.base_acoplada.estados[ind_en]]})

            autest_autval = {self.base_acoplada.estados[i]: comb_inters[i] for i in range(len(self.base_acoplada.estados))}

            comb_inters_nvl_key.append([self.legenda[i][j], autval_autest])
            comb_inters_est_key.append([self.legenda[i][j], autest_autval])

            comb_inters = namedtuple("comb_inters", ["nvlkey", "estkey"])

        return comb_inters(nvlkey = comb_inters_nvl_key, estkey = comb_inters_est_key)

    def LinhasNiveis(self, dado):

        for ind_col in range(len(self.CombInters(dado).nvlkey)):

            x_inicial = (self.min_x + self.max_x + (2*ind_col - len(self.CombInters(dado).nvlkey))*(self.lar_colunas + self.esp_colunas) + self.esp_colunas)/2
            x_final = x_inicial + self.lar_colunas
            x_med = (x_inicial + x_final)/2
            
            for ind_nvl, nvl in enumerate(self.CombInters(dado).nvlkey[ind_col][1].keys()):

                nivel_coords_x = [x_inicial, x_final]
                nivel_coords_y = [self.format_expr.ExtrairMult(nvl), self.format_expr.ExtrairMult(nvl)]
                str_tex_not_nvl = "E_" + str(ind_nvl + 1)
                str_tex_nvl = self.ExpressãoTeX([self.lista_resultados[0][1], (str_tex_not_nvl + ' = ', nvl)])
                str_latex_est = self.ExpressãoTeX([self.lista_resultados[0][1], ('', self.CombInters(dado).nvlkey[ind_col][1][nvl])]).replace(r'\left[','').replace(r'\right]','')

                self.eixos_dado_en.plot(nivel_coords_x, nivel_coords_y, marker = None, color = self.cor_lin_nvl[ind_col], linewidth = self.lar_lin_nivel)
                self.eixos_dado_en.text(x_med - self.mar_txt_nvl, self.format_expr.ExtrairMult(nvl), str_tex_nvl, fontsize=self.tam_txt_nvl, fontweight='bold', 
                                        color = self.cor_txt_nvl[ind_col], ha='right', va='center', bbox=dict(facecolor=self.cor_fd_nvl, 
                                        edgecolor=self.cor_bd_fd_est, boxstyle='round,pad='+str(self.tam_fundo_txt), alpha=self.transp_fd_nvl))
                self.eixos_dado_en.text(x_med, self.format_expr.ExtrairMult(nvl) + self.mar_txt_est*self.mar_txt_est, str_latex_est, fontsize=self.tam_txt_est, fontweight='bold', 
                                        color = self.cor_texto_est, ha='center', va='bottom', bbox=dict(facecolor=self.cor_fd_txt, edgecolor=self.cor_bd_fd_est, 
                                        boxstyle='round,pad='+str(self.tam_fundo_txt), alpha=self.transp_fd_est))

            self.eixos_dado_en.text(x_med/self.dif_x, self.rely_leg_cols, self.CombInters(dado).nvlkey[ind_col][0], 
                                    fontsize = self.tam_leg_cols, fontweight='bold', color = self.cor_leg_col, ha='center', va='center', bbox=dict(facecolor=self.cor_fd_leg_col, 
                                    edgecolor=self.cor_bd_fd_est, boxstyle='round,pad='+str(self.tam_fundo_txt), alpha=self.transp_fd_leg_col), transform=fig_dado_en.transFigure)

    def LinhasTracejadas(self, dado):

        for ind_col in range(len(self.CombInters(dado).estkey) - 1):

            linha1_x_inicial = (self.min_x + self.max_x + (2*ind_col - len(self.CombInters(dado).nvlkey) + 2)*(self.lar_colunas + self.esp_colunas) - self.esp_colunas)/2
            linha1_x_final = linha1_x_inicial + self.esp_colunas/2
            linha2_x_inicial = linha1_x_final
            linha2_x_final = linha2_x_inicial + self.esp_colunas/2

            for est in self.base_acoplada.estados:

                linha1_coord_x = [linha1_x_inicial, linha1_x_final]
                linha1_coord_y = [self.format_expr.ExtrairMult(self.CombInters(dado).estkey[ind_col][1][est]), self.format_expr.ExtrairMult(self.CombInters(dado).estkey[ind_col+1][1][est])]
                linha2_coord_x = [linha2_x_inicial, linha2_x_final]
                linha2_coord_y = 2*[linha1_coord_y[1]]

                linha1, = self.eixos_dado_en.plot(linha1_coord_x, linha1_coord_y, color = self.cor_lin_trac, linestyle='--', linewidth = self.lar_lin_trac)
                linha2, = self.eixos_dado_en.plot(linha2_coord_x, linha2_coord_y, color = self.cor_lin_trac, linestyle='--', linewidth = self.lar_lin_trac)
                linha1.set_dashes([self.tam_traço, self.esp_traço, 0, 0])
                linha2.set_dashes([self.tam_traço, self.esp_traço, 0, 0])
                
    def LinhasVerticais(self, dado):

        for ind_col, col in enumerate(self.CombInters(dado).nvlkey):

            linha_x_inicial = (self.min_x + self.max_x + (2*ind_col - len(self.CombInters(dado).nvlkey) + 2)*(self.lar_colunas + self.esp_colunas) - self.esp_colunas)/2
            linha_x_final = linha_x_inicial

            for ind_nvl in range(len(col[1])-1):

                med_niv_energ = self.format_expr.ExtrairMult(sum(list(col[1].keys())[ind_nvl:ind_nvl+2])/2)
                dif_niv_energ = list(col[1].keys())[ind_nvl+1] - list(col[1].keys())[ind_nvl]
                str_tex_dif = self.ExpressãoTeX([self.lista_resultados[0][1], ('', dif_niv_energ)]) 
                    
                self.eixos_dado_en.arrow(linha_x_final, med_niv_energ, 0, abs(self.format_expr.ExtrairMult(dif_niv_energ/2)) - self.mar_seta_vert*self.mar_seta_vert, length_includes_head=True, 
                                head_width=self.alt_ponta_seta, head_length=self.lar_ponta_seta, linewidth=self.lar_setas_vert, color=self.cor_seta_vert)
                self.eixos_dado_en.arrow(linha_x_final, med_niv_energ, 0, -abs(self.format_expr.ExtrairMult(dif_niv_energ/2)) + self.mar_seta_vert*self.mar_seta_vert, length_includes_head=True, 
                                head_width=self.alt_ponta_seta, head_length=self.lar_ponta_seta, linewidth=self.lar_setas_vert, color=self.cor_seta_vert)
                self.eixos_dado_en.text(linha_x_inicial + self.mar_txt_lin_vert, med_niv_energ, str_tex_dif, fontsize=self.tam_txt_dif_ener, fontweight='bold', 
                                color = self.cor_texto_est, ha='left', va='center', bbox=dict(facecolor=self.cor_fd_dif_nvl, edgecolor=self.cor_bd_fd_est, 
                                boxstyle='round,pad='+str(self.tam_fundo_txt), alpha=self.transp_fd_dif_nvl))
    
    def ExpressãoTeX(self, expr): #ESSE MÉTODO GERA A EXPRESSÃO LATEX CORRESPONDENTE DO ELEMENTO A SER PLOTADO NA INTERFACE

        rcParams['text.usetex'] = True

        if expr[0]==self.lista_resultados[0][1] or expr[0]==self.lista_resultados[1][0]: #Se a expressão for uma equação

            str_latex_expr = r"\begin{eqnarray*}" + expr[1][0] + sp.latex(expr[1][1]) + r"\end{eqnarray*}"
            str_latex_expr = str_latex_expr.replace(r'\cdot','').replace('log','ln')

            for nome_simb in list(self.format_expr.simbols.values()): str_latex_expr = str_latex_expr.replace(nome_simb[0], nome_simb[1])

            parenteses = [[ind, car] for ind, car in enumerate(str_latex_expr) if car==')' or car=='('][2:]
            lista_seps = [('(', '[', '{'), (')', ']', '}')]
            i,sep = 0,0
            separadores = parenteses.copy()

            while parenteses!=[]:

                if parenteses[i][1]=='(' and parenteses[i+1][1]==')' and i<len(parenteses)-1: 
                    
                    abre, fecha = parenteses.pop(i), parenteses.pop(i)
                    separadores[separadores.index(abre)] = [abre[0], lista_seps[0][sep]]
                    separadores[separadores.index(fecha)] = [fecha[0], lista_seps[1][sep]]

                    if i>len(parenteses)-1: i=len(parenteses)-1

                else: 
                    
                    if i<len(parenteses)-2: i+=1
                    else:

                        if sep<2: sep+=1
                        else: sep=2

                        i = 0

            for sep in separadores: str_latex_expr = str_latex_expr[:sep[0]] + sep[1] + str_latex_expr[sep[0]+1:]
            
        else: #Se a expressão for o hamiltoniano

            str_latex_expr = '$' + expr[1][0] + '=' + sp.latex(expr[1][1]) + '$'
            str_latex_expr = str_latex_expr.replace(r'\begin{matrix}',r'\begin{matrix}' + '{'+ self.base_acoplada.dim*'c'+ '}')
            str_latex_expr = str_latex_expr.replace('matrix','array')
            
            for nome_simb in list(self.format_expr.simbols.values()): str_latex_expr = str_latex_expr.replace(nome_simb[0], nome_simb[1])
        
        return str_latex_expr

    def PlotEnergia(self, dado):

        global fig_dado_en

        try: fig_dado_en
        except NameError: fig_dado_en = None

        if fig_dado_en is not None: plt.close(fig_dado_en)

        if dado==self.lista_resultados[0][0]:

            self.AjusteExpr()

            expr_tex_H = self.ExpressãoTeX([self.lista_resultados[0][0],('H', sum(self.H_inters, zeros(self.base_acoplada.dim)))])

            fig_dado_en = plt.figure(figsize=(6,6), dpi=100)
            fig_dado_en.set_facecolor('#010a1c')

            self.eixos_dado_en = fig_dado_en.add_subplot(111)
            self.eixos_dado_en.axis('off') #Desativando eixos
            self.eixos_dado_en.text(0.5, 0.5, expr_tex_H, fontsize=self.tam_texto_H, fontweight='bold', color = self.cor_texto_H, ha='center', 
                                    va='center', bbox=dict(facecolor=self.cor_fd_H, edgecolor=self.cor_bd_fd_H, boxstyle='round,pad=0.5', 
                                    alpha=self.transp_fd_H), transform=fig_dado_en.transFigure)

        else:

            self.AjusteDiag()

            list_CombInters = list(chain(*[inters[1].keys() for inters in self.CombInters(dado).nvlkey]))

            fig_dado_en = plt.figure(figsize=(8, 2), dpi=100)
            fig_dado_en.set_facecolor('#010a1c')
            fig_dado_en.subplots_adjust(left=self.marg_hori_diag, right=1-self.marg_hori_diag, top=1-self.marg_topo_diag, bottom=self.marg_base_diag)
            self.eixos_dado_en = fig_dado_en.add_subplot(111)
            self.eixos_dado_en.axis('off') #Desativando eixos
            min_energia = self.format_expr.ExtrairMult(min(list_CombInters)) #Mínimo de energia
            max_energia = self.format_expr.ExtrairMult(max(list_CombInters)) #Máximo de energia
            larg_lin_nvl = float((self.lar_lin_nivel*(max_energia - min_energia))/(72*self.eixos_dado_en.get_window_extent().transformed(fig_dado_en.dpi_scale_trans.inverted()).height)) #Largura das linhas de nível em unidades de energia
            self.eixos_dado_en.set_xlim(self.min_x, self.max_x) #Configurando limites para o eixo x
            self.eixos_dado_en.set_ylim(min_energia - larg_lin_nvl, max_energia + larg_lin_nvl) #Configurando limites para o eixo y
            self.eixos_dado_en.set_position([0, 0, 1, 1])
            self.LinhasNiveis(dado)
            self.LinhasTracejadas(dado)
            self.LinhasVerticais(dado)
            fig_dado_en.tight_layout()

    def PlotFuncao(self, func):

        global fig_eq

        self.AjusteExpr()

        expr_tex = self.ExpressãoTeX([self.lista_resultados[1][0], (func[0] + '(T)' + '=', func[1])])

        try: fig_eq
        except NameError: fig_eq = None

        if fig_eq is not None: plt.close(fig_eq)

        fig_eq = Figure(figsize=(6,6), dpi=100)
        fig_eq.set_facecolor('#010a1c')

        eixos_eq = fig_eq.add_subplot(111)
        eixos_eq.axis('off') #Desativando eixos
        eixos_eq.text(0.5, 0.5, expr_tex, fontsize=self.tam_texto_expr, fontweight='bold', color = self.cor_texto_expr, ha='center', va='center', bbox=dict(facecolor=self.cor_fd_expr, 
                      edgecolor=self.cor_bd_fd_expr, boxstyle='round,pad=0.5', alpha=self.transp_fd_expr), transform=fig_eq.transFigure)

    def PlotGrafico(self, func): #Essa função plota os gráficos das quantidades magnéticas e termodinâmicas do sistema

        global fig_graf

        self.AjusteGraf()

        try: fig_graf
        except NameError: fig_graf = None

        if fig_graf is not None: plt.close(fig_graf)

        self.simb_vals = (True, True, True, True) #real = True, constant = True, positive = True, comutative = True
        self.var_vals = (True, False, True, True) #real = True, constant = False, positive = True, comutative = True

        # expr = Expressões(self.sistema.sinal_J)

        # g = expr.CriarSimb(['Constante giromagnética', self.simb_vals])
        # k = expr.CriarSimb(['Constante de Boltzmann', self.simb_vals]) #Constante de Boltzmann
        # n = expr.CriarSimb(['Número de dímeros', self.simb_vals]) #Número de dímeros
        # μ0 = expr.CriarSimb(['Momento do magnético do spin', self.simb_vals]) #Permeabilidade magnética do vácuo
        # μB = expr.CriarSimb(['Momento do campo magnético', self.simb_vals]) #Permeabilidade magnética do vácuo
        # β = expr.CriarSimb(['Fator de Boltzmann', self.var_vals])  #Fator beta (β = 1/(kT))
        # t = expr.CriarSimb(['Temperatura', self.var_vals])  #Variável de substituição
        # x = expr.CriarSimb(['x', self.var_vals])

        # expres = Expressões(self.sistema.sinal_J)
        
        #const_mul = [n*J, n*k, n*J, k/J, n*g*μB, n*(g*μB)**2/k*t]

        #expr_graf = self.sistema.Propriedades(func[0], 'expandida', 'T')[0]

        #expr_graf = expr_graf.subs(t, J*x/k)
        #expr_graf = expr_graf/const_mul[self.sistema.lista_propriedades.index(func)]

        # fig_graf = Figure(figsize=(6, 6), dpi=100)
        # fig_graf.subplots_adjust(left=self.marg_hori_graf, right=1-self.marg_hori_graf, top=1-self.marg_topo_graf, bottom=self.marg_base_graf)
        # fig_graf.set_facecolor('#010a1c')

        # eixos_graf = fig_graf.add_subplot(111)
        # eixos_graf.spines['bottom'].set_color('white')
        # eixos_graf.spines['top'].set_color('white') 
        # eixos_graf.spines['right'].set_color('white')
        # eixos_graf.spines['left'].set_color('white')
        # eixos_graf.tick_params(axis='x', colors='white')
        # eixos_graf.tick_params(axis='y', colors='white')
        # eixos_graf.set_xlabel("$K_{B}T/J$", color='white')
        # eixos_graf.set_ylabel('$' + self.func[1] + '/' + str(const_mul[self.sistema.lista_propriedades.index(self.func)]).replace('*','') + '$', color='white')
        # eixos_graf.set_facecolor(self.cor_fundo_graf)
        # eixos_graf.patch.set_alpha(self.transp_fd_graf)

        # x_inf = 0
        # x_sup = 20

        # lista_X = [x for x in np.arange(0.1,x_sup,0.1)]
        # lista_F = [float(self.expr_graf.subs(x,val_x)) for val_x in lista_X]

        # eixos_graf.set_xlim(x_inf,x_sup)

        # if self.expr_graf == 0: eixos_graf.set_ylim(0, 1)
        # else: eixos_graf.set_ylim(min(lista_F), max(lista_F))

        # eixos_graf.plot(lista_X, lista_F, color=self.cor_curva_graf)

class Interface:

    def __init__(self, interface):

        self.interface = interface
        self.janela = Tk()
        self.dados_plot = ['Distribuição de energia', 'Propriedades termodinâmicas']
        self.tag_setas = [
                            ('seta esq 1', 'seta dir 1'),
                            ('seta esq 2', 'seta dir 2'),
                            ('seta esq 3', 'seta dir 3')
                        ]
        
    def ConfigInterface(self):
        
        self.indice_diag = 0 #indice tela inicial para dados do diagrama
        fator_tela = 0.898 #Porcentagem visível da altura da tela (sem a barra de tarefas do Windows)

        self.lar_tela_pxls = self.janela.winfo_screenwidth() #Largura da tela em pixels
        self.alt_tela_pxls = self.janela.winfo_screenheight() #Altura da tela em pixels

        self.lar_jan_pxls = int(self.lar_tela_pxls) #Largura da janela em pixels
        self.alt_jan_pxls = int(fator_tela*self.alt_tela_pxls) #Altura da janela em pixels
        
        self.janela.title("Cálculo de dímeros")
        self.janela.configure(background = '#211954')
        self.janela.geometry(str(self.lar_jan_pxls) + "x" + str(self.alt_jan_pxls))
        self.janela.resizable(False, False)

        ajust_hor_tela = -int(self.alt_tela_pxls) // 90

        self.janela.geometry("+{}+{}".format(ajust_hor_tela, 0))
        
        self.marg_frames_x = 0.01 #Margem horizontal do frames
        self.marg_frames_y = 0.01 #Margem dos frames superior e inferior em relação à borda
        self.marg_dados_frams = 0.006 #Margem entre os frames de dados
        self.marg_ctrle_frams = 0.000 #Margem entre os frames de controle
        self.alt_frame_input = 0.060 #Altura do frame dos inputs
        self.alt_frame_setas = 0.040 #Altura do frame do controle dos gráficos
        self.alt_frame_exprs = 0.160 #Altura do frame das expressões
        self.alt_frame_plots = [0.914,
                                0.834, #Altura do frame dos gráficos
                                0.668]

        self.larg_borda_frames = 1.0

        self.cor_dados_frames = '#010a1c' #Cor do frame dos gráficos e diagramas
        self.cor_ctrle_frames = '#000000' #Cor dos frames de controle
        self.cor_borda_frames = '#2d2275' #Cor da borda dos frames

        self.marg_lbl_finput_y = 0.18 #Margem das labels em relação à borda superior
        self.marg_ent_finput_y = 0.15 #Margem das entradas em relação à borda superior

        self.lar_entradas = 0.03 #Largura das entradas
        self.alt_entradas = 0.7 #Altura das entradas

        self.font_labels = 'verdana' #Fonte das labels
        self.cor_labels = 'white' #Cor das labels
        self.tam_labels = 9 #Tamanho da fonte das labels

        self.relx_lbl_spin1 = 0.01 #Posição da primeira label (spin 1)

        self.marg_lbl_entr = 0.00 #Margem das labels em relação à respectiva entrada
        self.marg_entr_lbl = 0.015 #Margem entre a entrada e a label seguinte

        self.larg_bot_input = 0.1
        self.alt_bot_input = 0.7

        self.marg_cvcb_entr = 0.013 #margem do canva do checkbox em relação à última entrada
        self.rely_cvcb = 0.0153 #posição y do canva do checkbox
        self.marg_botao_cb = 0.05 #Margem do botao em relação ao último checkbox

        self.diam_checkbox = 0.013 #diâmetro do checkbox
        self.marg_lbl_canva_x = 0.0073 #margem da primeira label em relação à borda esquerda
        self.marg_cb_canva_y = 0.0058 #margem do checkbox em relação à borda superior do canva
        self.marg_cb_lbl = 0.0073 #margem do checkbox em relação à label seguinte
        self.marg_lbl_cb = 0 #Margem das labels em relação aos respectivos checkboxes

        self.alt_setas = 0.011
        self.marg_setas = 0.175
        self.rely_tit_graf = -0.1
        self.rely_tit_diag = -0.1

        self.cor_lin_ext_setas = '#6c788c' #Cor da linha externa das setas
        self.lar_lin_ext_setas = 0.000732

        self.cor_setas = 'white'

    def Widgets(self):

        self.ConfigInterface()

        #Frames

        frame_input = Frame(self.janela, bd=4, bg=self.cor_ctrle_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_select_1 = Frame(self.janela, bd=4, bg=self.cor_ctrle_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_select_2 = Frame(self.janela, bd=4, bg=self.cor_ctrle_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_select_3 = Frame(self.janela, bd=4, bg=self.cor_ctrle_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_exprs = Frame(self.janela, bd=4, bg=self.cor_dados_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_plots = Frame(self.janela, bd=4, bg=self.cor_dados_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)

        rely_frame_input = self.marg_frames_y
        rely_frame_grafs = self.marg_frames_y + self.alt_frame_input + self.marg_dados_frams

        frame_input.place(relx = self.marg_frames_x, rely = rely_frame_input, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_input)
        self.frame_plots.place(relx = self.marg_frames_x, rely = rely_frame_grafs, relwidth = 1 - 2*self.marg_frames_x, relheight = 1 - rely_frame_grafs - self.marg_frames_y)
        
        #Títulos entradas

        lbl_spin1 = Label(frame_input, text="Spin 1: ", bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold'))
        lbl_spin2 = Label(frame_input, text="Spin 2: ", bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold'))
        lbl_int_zmn = Label(frame_input, text="α: ", bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold'))
        lbl_int_dip = Label(frame_input, text="δ: ", bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold'))

        lrel_lbl_spin1 = lbl_spin1.winfo_reqwidth()/self.lar_tela_pxls
        lrel_lbl_spin2 = lbl_spin2.winfo_reqwidth()/self.lar_tela_pxls
        lrel_lbl_int_zmn = lbl_int_zmn.winfo_reqwidth()/self.lar_tela_pxls
        lrel_lbl_int_dip = lbl_int_dip.winfo_reqwidth()/self.lar_tela_pxls

        relx_lbl_spin2 = self.relx_lbl_spin1 + lrel_lbl_spin1 + self.marg_lbl_entr + self.lar_entradas + self.marg_entr_lbl
        relx_lbl_int_zmn = relx_lbl_spin2 + lrel_lbl_spin2 + self.marg_lbl_entr + self.lar_entradas + self.marg_entr_lbl
        relx_lbl_int_dip = relx_lbl_int_zmn + lrel_lbl_int_zmn + self.marg_lbl_entr + self.lar_entradas + self.marg_entr_lbl
        
        lbl_spin1.place(relx = self.relx_lbl_spin1, rely = self.marg_lbl_finput_y)
        lbl_spin2.place(relx = relx_lbl_spin2, rely = self.marg_lbl_finput_y)
        lbl_int_zmn.place(relx = relx_lbl_int_zmn, rely = self.marg_lbl_finput_y)
        lbl_int_dip.place(relx = relx_lbl_int_dip, rely = self.marg_lbl_finput_y)

        #Entradas

        relx_entr_spin1 = self.relx_lbl_spin1 + lrel_lbl_spin1 + self.marg_lbl_entr
        relx_entr_spin2 = relx_lbl_spin2 + lrel_lbl_spin2 + self.marg_lbl_entr
        relx_entr_int_zmn = relx_lbl_int_zmn + lrel_lbl_int_zmn + self.marg_lbl_entr
        relx_entr_int_dip = relx_lbl_int_dip + lrel_lbl_int_dip + self.marg_lbl_entr

        self.entr_spin1 = Entry(frame_input)
        self.entr_spin2 = Entry(frame_input)
        self.entr_int_zmn = Entry(frame_input)
        self.entr_int_dip = Entry(frame_input)

        self.entr_spin1.place(relx = relx_entr_spin1, rely = self.marg_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)
        self.entr_spin2.place(relx = relx_entr_spin2, rely = self.marg_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)
        self.entr_int_zmn.place(relx = relx_entr_int_zmn, rely = self.marg_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)
        self.entr_int_dip.place(relx = relx_entr_int_dip, rely = self.marg_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)

        #Checkboxes

        self.canva_checkbox = Canvas(self.janela, width = 50, height = 50, bg=self.cor_ctrle_frames, highlightthickness = 0) #Criando canva

        lbl_J_pos = Label(self.canva_checkbox, text="J > 0: ", bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold')) #Criando título para J>0
        lbl_J_neg = Label(self.canva_checkbox, text="J < 0: ", bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold')) #Criando título para J<0

        larg_J_pos = lbl_J_pos.winfo_reqwidth() #Largura do titulo checkbox 1 em pixels
        larg_J_neg = lbl_J_neg.winfo_reqwidth() #Largura do título checkbox 2 em pixels

        lar_canva_cb = round(2*(self.marg_lbl_canva_x + self.diam_checkbox + self.marg_lbl_cb + self.marg_cb_lbl/2)*self.lar_tela_pxls) + larg_J_pos + larg_J_neg #Largura do canva do checkbox em pixels
        alt_canva_cb = round((2*self.marg_cb_canva_y + self.diam_checkbox)*self.lar_tela_pxls) #Altura do canva do checkbox em pixels 
        relx_canva_cb = relx_entr_int_dip + self.lar_entradas + self.marg_cvcb_entr #posição relativa x do canva do checkbox em pixels
        
        lbl_J_pos.place(relx = self.marg_lbl_canva_x*self.lar_tela_pxls/lar_canva_cb, rely = 0.20) #Posicionando título do checkbox 1 
        lbl_J_neg.place(relx = 1 - ((self.marg_lbl_canva_x + self.diam_checkbox  + self.marg_lbl_cb)*self.lar_tela_pxls + larg_J_neg)/lar_canva_cb, rely = 0.20) #Posicionando título do checkbox 2
        
        self.canva_checkbox.config(width = lar_canva_cb, height = alt_canva_cb) #Alterando as dimensões do canva checkbox após ser criado
        self.canva_checkbox.place(relx = relx_canva_cb, rely = self.rely_cvcb) #Posicionando o canva checkbox na janela

        x_esq_1, y_esq_1  = round((self.marg_lbl_canva_x + self.marg_lbl_cb)*self.lar_tela_pxls) + larg_J_pos, round(self.marg_cb_canva_y*self.lar_tela_pxls) #Coordenadas do ponto esquerdo do checkbox 1 em pixels
        x_dir_1, y_dir_1 = x_esq_1 + round(self.diam_checkbox*self.lar_tela_pxls), y_esq_1 + round(self.diam_checkbox*self.lar_tela_pxls) #Coordenadas do ponto direito do checkbox 1 em pixels

        x_esq_2, y_esq_2 = x_dir_1 + round((self.marg_cb_lbl + self.marg_lbl_cb)*self.lar_tela_pxls) + larg_J_neg, y_esq_1 #Coordenadas do ponto esquerdo checkbox 2 em pixels
        x_dir_2, y_dir_2 = x_esq_2 + round(self.diam_checkbox*self.lar_tela_pxls), y_dir_1 #Coordenadas do ponto direito do checkbox 2 em pixels

        coords_checkboxes = [(x_esq_1, y_esq_1, x_dir_1, y_dir_1), (x_esq_2, y_esq_2, x_dir_2, y_dir_2)]
        self.val_logico_cb = [False, False]
        self.canva_checkbox.bind("<Button-1>", lambda event: self.SelecionarCB(event, coords_checkboxes, self.val_logico_cb))
        self.MarcarCB(coords_checkboxes, self.val_logico_cb)

        #Botão do input

        bt_gerar = Button(frame_input, text="Calcular", bd=3, bg='white', fg='black', font=('verdana',8,'bold'), command=self.Input) #Criando botão
        bt_gerar.place(relx = relx_canva_cb + lar_canva_cb/self.lar_jan_pxls + self.marg_botao_cb, rely = self.marg_lbl_finput_y, relwidth=self.larg_bot_input, relheight=self.alt_bot_input) #Posicionando botão

        #Canvas das setas

        lar_setas = ((3**1/2)/2)*self.alt_setas*self.lar_tela_pxls #Largura das setas em pixels
        alt_canva_setas = (self.alt_setas + 2*self.lar_lin_ext_setas)*self.lar_tela_pxls #Altura do canva das setas em pixels
        self.lar_canva_setas = 2*lar_setas + self.marg_setas*self.lar_tela_pxls #Largura do canva das setas em pixels
        relx_canva_bs = (1 - self.lar_canva_setas/self.lar_jan_pxls)/2 #Posição x relativa do canva na janela

        self.canva_setas_1 = Canvas(self.frame_select_1, width = self.lar_canva_setas, height = alt_canva_setas, bg=self.cor_ctrle_frames, highlightthickness = 0) #Criando primeiro canva
        self.canva_setas_2 = Canvas(self.frame_select_2, width = self.lar_canva_setas, height = alt_canva_setas, bg=self.cor_ctrle_frames, highlightthickness = 0) #Criando segundo canva
        self.canva_setas_3 = Canvas(self.frame_select_3, width = self.lar_canva_setas, height = alt_canva_setas, bg=self.cor_ctrle_frames, highlightthickness = 0) #Criando terceiro canva

        self.canva_setas_1.place(relx = relx_canva_bs, rely = 0) #Posicionando primeiro canva
        self.canva_setas_2.place(relx = relx_canva_bs, rely = 0) #Posicionando segundo canva
        self.canva_setas_3.place(relx = relx_canva_bs, rely = 0) #Posicionando terceiro canva

        #Títulos dos canvas

        self.lbl_select_1 = Label(self.canva_setas_1, text = '', bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold')) #Criando primeiro título
        self.lbl_select_2 = Label(self.canva_setas_2, text = '', bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold')) #Criando segundo título
        self.lbl_select_3 = Label(self.canva_setas_3, text = '', bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold')) #Criando terceiro título

        self.lrel_lbl_1 = self.lbl_select_1.winfo_reqwidth()/self.lar_canva_setas #Largura relativa do primeiro título em relação ao canva
        self.lrel_lbl_2 = self.lbl_select_2.winfo_reqwidth()/self.lar_canva_setas #Largura relativa do segundo título em relação ao canva
        self.lrel_lbl_3 = self.lbl_select_3.winfo_reqwidth()/self.lar_canva_setas #Largura relativa do terceiro título em relação ao canva

        self.lbl_select_1.place(relx = (1 - self.lrel_lbl_1)/2, rely = self.rely_tit_diag) #Posicionando primeiro título
        self.lbl_select_2.place(relx = (1 - self.lrel_lbl_1)/2, rely = self.rely_tit_graf) #Posicionando segundo título
        self.lbl_select_3.place(relx = (1 - self.lrel_lbl_1)/2, rely = self.rely_tit_graf) #Posicionando terceiro título

        #Setas

        x_esq_1, y_esq_1 = 0, self.alt_setas*self.lar_tela_pxls/2 #Coordenadas do ponto esquerdo da seta esquerda em pixels
        x_inf_1, y_inf_1 = x_esq_1 + lar_setas, alt_canva_setas #Coordenadas do ponto inferior da seta esquerda em pixels
        x_sup_1, y_sup_1 = x_esq_1 + lar_setas, 0 #Coordenadas do ponto superior da seta esquerda em pixels

        x_dir_2, y_dir_2 = self.lar_canva_setas, self.alt_setas*self.lar_tela_pxls/2 #Coordenadas do ponto direito da seta direita em pixels
        x_inf_2, y_inf_2 = x_dir_2 - lar_setas, alt_canva_setas #Coordenadas do ponto inferior da seta direita em pixels
        x_sup_2, y_sup_2 = x_dir_2 - lar_setas, 0 #Coordenadas do ponto superior da seta direita em pixels

        coords_seta_esq = (x_esq_1, y_esq_1, x_inf_1, y_inf_1, x_sup_1, y_sup_1) #Reunindo coordenadas da seta esquerda
        coords_seta_dir = (x_dir_2, y_dir_2, x_inf_2, y_inf_2, x_sup_2, y_sup_2) #Reunindo coordenadas da seta direita

        self.seta_esq_1 = self.canva_setas_1.create_polygon(coords_seta_esq, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas, tags=self.tag_setas[0][0]) #Seta esquerda do primeiro canva
        self.seta_dir_1 = self.canva_setas_1.create_polygon(coords_seta_dir, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas, tags=self.tag_setas[0][1]) #Seta direita do primeiro canva

        self.seta_esq_2 = self.canva_setas_2.create_polygon(coords_seta_esq, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas, tags=self.tag_setas[1][0]) #Seta esquerda do segundo canva
        self.seta_dir_2 = self.canva_setas_2.create_polygon(coords_seta_dir, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas, tags=self.tag_setas[1][1]) #Seta direita do segundo canva

        self.seta_esq_3 = self.canva_setas_3.create_polygon(coords_seta_esq, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas, tags=self.tag_setas[2][0]) #Seta esquerda do terceiro canva
        self.seta_dir_3 = self.canva_setas_3.create_polygon(coords_seta_dir, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas, tags=self.tag_setas[2][1]) #Seta direita do terceiro canva

        #Função das setas 

        self.canva_setas_1.tag_bind(self.seta_esq_1, '<ButtonPress-1>', self.PressionarSeta) #Pressionar mouse sobre a seta esquerda do primeiro canva
        self.canva_setas_1.tag_bind(self.seta_esq_1, '<ButtonRelease-1>', self.SoltarSeta) #Soltar mouse sobre a seta esquerda do primeiro canva
        self.canva_setas_1.tag_bind(self.seta_dir_1, '<ButtonPress-1>', self.PressionarSeta) #Pressionar mouse sobre a seta direita do primeiro canva
        self.canva_setas_1.tag_bind(self.seta_dir_1, '<ButtonRelease-1>', self.SoltarSeta) #Soltar mouse sobre a seta direita do primeiro canva

        self.canva_setas_2.tag_bind(self.seta_esq_2, '<ButtonPress-1>', self.PressionarSeta) #Pressionar mouse sobre a seta esquerda do segundo canva
        self.canva_setas_2.tag_bind(self.seta_esq_2, '<ButtonRelease-1>', self.SoltarSeta) #Soltar mouse sobre a seta esquerda do segundo canva
        self.canva_setas_2.tag_bind(self.seta_dir_2, '<ButtonPress-1>', self.PressionarSeta) #Pressionar mouse sobre a seta direita do segundo canva
        self.canva_setas_2.tag_bind(self.seta_dir_2, '<ButtonRelease-1>', self.SoltarSeta) #Soltar mouse sobre a seta direita do segundo canva

        self.canva_setas_3.tag_bind(self.seta_esq_3, '<ButtonPress-1>', self.PressionarSeta) #Pressionar mouse sobre a seta esquerda do terceiro canva
        self.canva_setas_3.tag_bind(self.seta_esq_3, '<ButtonRelease-1>', self.SoltarSeta) #Soltar mouse sobre a seta esquerda do terceiro canva
        self.canva_setas_3.tag_bind(self.seta_dir_3, '<ButtonPress-1>', self.PressionarSeta) #Pressionar mouse sobre a seta direita do terceiro canva
        self.canva_setas_3.tag_bind(self.seta_dir_3, '<ButtonRelease-1>', self.SoltarSeta) #Soltar mouse sobre a seta direita do terceiro canva

        self.janela.mainloop() 

    def SelecionarCB(self, evento, coords_checkboxes, val_logico_cb): #Essa função permite que a seleção do checkbox seja feita com o mouse

        self.val_logico_cb = val_logico_cb
        x, y = evento.x, evento.y #capturando as coordenadas do botão esquerdo do mouse ao ser pressionado

        for i, (x0, y0, x1, y1) in enumerate(coords_checkboxes): 

            if x0 <= x <= x1 and y0 <= y <= y1 and not self.val_logico_cb[i]: #se as coordenadas do botão do mouse estiver sobre o checkbox e se o valor lógico dele for falso

                self.val_logico_cb[i] = x0 <= x <= x1 and y0 <= y <= y1 and not self.val_logico_cb[i] #ele muda para verdadeiro
                self.val_logico_cb[i-1] = False #o outro checkbox muda para falso

                self.MarcarCB(coords_checkboxes, self.val_logico_cb) #e a marcação no interior do checkbox aparece

    def MarcarCB(self, coords_checkboxes, val_logico_cb): #Essa função cria a marcação no interior do checkbox quando ele é selecionado

        for i, (valor_logico, (x0, y0, x1, y1)) in enumerate(zip(val_logico_cb, coords_checkboxes)):

            self.canva_checkbox.create_oval(x0, y0, x1, y1, outline="black", width=2, fill="white") #Criando o círculo dos checkboxes

            if valor_logico: #se o valor lógico de um checkbox for TRUE,

                #as coordenadas do centro do círculo são calculadas

                centro_cb_x = (x0 + x1) / 2 
                centro_cb_y = (y0 + y1) / 2
                espaçamento = round(0.0047*self.lar_tela_pxls)

                self.canva_checkbox.create_oval(centro_cb_x - espaçamento, centro_cb_y - espaçamento, centro_cb_x + espaçamento, centro_cb_y + espaçamento, outline="black", width=0, fill="black", tags="circulo interno") #e o círculo interno é criado com uma margem especificada

            else: self.canva_checkbox.delete("circulo interno") #limpando o canva dos checkboxes

    def PressionarSeta(self, evento):
        
        canva_setas = evento.widget #canva que contém a seta pressionada
        tag = ' '.join(canva_setas.gettags(canva_setas.find_closest(evento.x, evento.y)[0])[0:-1]) #Obtem a tag da seta pressionada a partir do ID
 
        if tag==self.tag_setas[0][0]: seta = self.seta_esq_1
        elif tag==self.tag_setas[0][1]: seta = self.seta_dir_1
        elif tag==self.tag_setas[1][0]: seta = self.seta_esq_2
        elif tag==self.tag_setas[1][1]: seta = self.seta_dir_2
        elif tag==self.tag_setas[2][0]: seta = self.seta_esq_3
        else: seta = self.seta_dir_3
        
        canva_setas.itemconfig(seta, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        canva_setas.move(seta, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSeta(self, evento):

        canva_setas = evento.widget #canva que contém a seta solta
        tag = ' '.join(canva_setas.gettags(canva_setas.find_closest(evento.x, evento.y)[0])[0:-1]) #Obtem a tag da seta solta a partir do ID

        if tag==self.tag_setas[0][0]: #tag = 'seta esq 1'
            
            seta = self.seta_esq_1 #seta esquerda do seletor 1
            self.ind_select_1 = (self.ind_select_1 - 1)%len(self.dados_plot) #O índice alterna entre 1 e 0 cada vez que a seta esquerda é solta
            self.ind_select_2, self.ind_select_3 = 0, 0 #O índice dos seletores 3 são zerados toda vez que o seletor 1 é passado

        elif tag==self.tag_setas[0][1]: #tag = 'seta dir 1'
            
            seta = self.seta_dir_1 #seta direita do seletor 2
            self.ind_select_1 = (self.ind_select_1 + 1)%len(self.dados_plot) #O índice do seletor 1 alterna entre 0 e 1 cada vez que a seta direita é solta
            self.ind_select_2, self.ind_select_3 = 0, 0 #O índice dos seletores 3 são zerados toda vez que o seletor 1 é passado

        elif tag==self.tag_setas[1][0]: #tag = 'seta esq 2'
            
            seta = self.seta_esq_2 #seta esquerda do seletor 2
            num_vals_select_2 = len(list(self.dict_props.items())) if self.ind_select_1 else len(self.lista_str_result[0]) #número de valores do índice do seletor 2     
            self.ind_select_2 = (self.ind_select_2 - 1)%num_vals_select_2
            self.ind_select_3 = 0 #O índice do seletor 3 é zerado toda vez que o seletor 1 é passado

        elif tag==self.tag_setas[1][1]: #tag = 'seta dir 2'
        
            seta = self.seta_dir_2 #seta direita do seletor 2
            num_vals_select_2 = len(list(self.dict_props.items())) if self.ind_select_1 else len(self.lista_str_result[0]) #número de valores do índice do seletor 2     
            self.ind_select_2 = (self.ind_select_2 + 1)%num_vals_select_2
            self.ind_select_3 = 0 #O índice do seletor 3 é zerado toda vez que o seletor 1 é passado

        elif tag==self.tag_setas[2][0]: #tag = 'seta esq 3'
        
            seta = self.seta_esq_3    
            self.ind_select_3 = (self.ind_select_3 + 1)%2 #O índice do seletor 2 é zerado toda vez que o seletor 2 é passado

        else: #tag = 'seta dir 3'
        
            seta = self.seta_dir_3
            self.ind_select_3 = (self.ind_select_3 - 1)%2 #O índice do seletor 2 é zerado toda vez que o seletor 2 é passado

        self.Plot_Dados(self.ind_select_1, self.ind_select_2, self.ind_select_3)
        canva_setas.itemconfig(seta, fill='white')  #Restaura a cor original
        canva_setas.move(seta, 0, -2)  #Move o triângulo de volta para cima

    def Plot_Dados(self, ind_select_1, ind_select_2, ind_select_3):

        self.lbl_select_1.config(text = self.dados_plot[ind_select_1])
        self.lbl_select_1.place(relx = (1 - self.lbl_select_1.winfo_reqwidth()/self.lar_canva_setas)/2, rely = self.rely_tit_diag)
        
        self.lbl_select_2.config(text = self.lista_str_result[0][ind_select_1])
        self.lbl_select_2.place(relx = (1 - self.lbl_select_2.winfo_reqwidth()/self.lar_canva_setas)/2, rely = self.rely_tit_diag)
        
        rely_frame_select_1 = self.alt_frame_input + self.marg_frames_y + self.marg_ctrle_frams
        rely_frame_select_2 = rely_frame_select_1 + self.alt_frame_setas + self.marg_ctrle_frams

        self.frame_select_1.place(relx = self.marg_frames_x, rely = rely_frame_select_1, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_setas)
        self.frame_select_2.place(relx = self.marg_frames_x, rely = rely_frame_select_2, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_setas)
        
        if ind_select_1: 

            rely_frame_exprs = rely_frame_select_2 + self.alt_frame_setas + self.marg_dados_frams
            rely_frame_plots = rely_frame_exprs + self.alt_frame_exprs + self.marg_ctrle_frams

            self.frame_exprs.place(relx = self.marg_frames_x, rely = rely_frame_exprs, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_exprs)
            self.frame_plots.place(relx = self.marg_frames_x, rely = rely_frame_plots, relwidth = 1 - 2*self.marg_frames_x, relheight = 1 - rely_frame_plots - self.marg_frames_y)

            self.lbl_select_2.config(text = list(self.dict_props.keys())[ind_select_2])
            self.lrel_lbl_2 = self.lbl_select_2.winfo_reqwidth()/self.lar_canva_setas
            self.lbl_select_2.place(relx = (1 - self.lrel_lbl_2)/2, rely = self.rely_tit_graf)

            self.resultado.PlotFuncao(list(self.dict_props.values())[ind_select_2])
            self.resultado.PlotGrafico(list(self.dict_props.values())[ind_select_2])
            
            canvas_expr = FigureCanvasTkAgg(fig_eq, master=self.frame_exprs)
            canvas_graf = FigureCanvasTkAgg(fig_graf, master=self.frame_plots)
            canvas_expr.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)
            canvas_graf.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)

        else: 
            
            self.lbl_select_2.config(text = self.lista_str_result[0][ind_select_2])
            self.lrel_lbl_2 = self.lbl_select_2.winfo_reqwidth()/self.lar_canva_setas
            self.lbl_select_2.place(relx = (1 - self.lrel_lbl_2)/2, rely = self.rely_tit_graf)
            self.frame_exprs.place(relx = self.marg_frames_x, rely = rely_frame_select_2, relwidth = 1 - 2*self.marg_frames_x, relheight = 0)

            if ind_select_2 and len(self.sistema.Hamiltoniano())>2:
                
                rely_frame_select_3 = rely_frame_select_2 + self.alt_frame_setas + self.marg_ctrle_frams
                rely_frame_plots = rely_frame_select_3 + self.alt_frame_setas + self.marg_dados_frams
                self.frame_select_3.place(relx = self.marg_frames_x, rely = rely_frame_select_3, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_setas)
                self.frame_plots.place(relx = self.marg_frames_x, rely = rely_frame_plots, relwidth = 1 - 2*self.marg_frames_x, relheight = 1 - rely_frame_plots - self.marg_frames_y)
                self.resultado.PlotEnergia(ind_select_3)
                self.lbl_select_3.config(text = ' | '.join([comb_inters[0] for comb_inters in self.resultado.CombInters(ind_select_3).nvlkey]))
                self.lrel_lbl_3 = self.lbl_select_3.winfo_reqwidth()/self.lar_canva_setas
                self.lbl_select_3.place(relx = (1 - self.lrel_lbl_3)/2, rely = self.rely_tit_graf)

            else:

                rely_frame_plots = rely_frame_select_2 + self.alt_frame_setas + self.marg_dados_frams
                self.frame_select_3.place(relx = self.marg_frames_x, rely = rely_frame_select_2, relwidth = 1 - 2*self.marg_frames_x, relheight = 0)
                self.frame_plots.place(relx = self.marg_frames_x, rely = rely_frame_plots, relwidth = 1 - 2*self.marg_frames_x, relheight = 1 - rely_frame_plots - self.marg_frames_y)
                self.resultado.PlotEnergia(self.lista_str_result[0][ind_select_2])

            canvas_dado_en = FigureCanvasTkAgg(fig_dado_en, master=self.frame_plots)
            canvas_dado_en.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)

    def Input(self):

        self.ind_select_1 = 0 
        self.ind_select_2 = 0 
        self.ind_select_3 = 0

        #Dados de entrada (input)

        try:

            # spin1 = Rational(self.entr_spin1.get())
            # spin2 = Rational(self.entr_spin2.get())
            # int_zmn_abs = Rational(self.entr_int_zmn.get())
            # int_dip_abs = Rational(self.entr_int_dip.get())
            # bool_sinal_J = True

            spin1 = Rational('1/2')
            spin2 = Rational('1/2')
            int_zmn_abs = Rational('0')
            int_dip_abs = Rational('0')
            bool_sinal_J = self.val_logico_cb[0]
            
            if not(4*float(spin1)%2==0 and 4*float(spin2)%2==0 and 0<float(spin1)<=1 and 0<float(spin2)<=1 and int_zmn_abs>=0 and int_dip_abs>=0): 
                raise ValueError("Os spins devem ser inteiros ou semi-inteiros positivos e menores ou iguais a 1 e as constantes de interação devem ser não negativas!")
            
            else: 
                
                self.sistema = Sistema([spin1, spin2], bool_sinal_J, [int_zmn_abs, int_dip_abs])
                self.dict_props = self.sistema.Propriedades()
                self.resultado = Resultados(self.sistema)
                self.lista_str_result = self.resultado.lista_resultados
                self.Plot_Dados(0,0,0)
        
        except ValueError as ve: messagebox.showerror("Erro", f"Valor(es) incorreto(s).\nDetalhes do erro: {ve}")

interface = Interface('USUARIO').Widgets()
