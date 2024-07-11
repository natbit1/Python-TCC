#DETERMINAÇÃO DO COMPORTAMENTO MAGNÉTICO DE UM SISTEMA DE DÍMEROS DESACOPLADOS DE SPINS SUJEITOS À INTERAÇÃO DE TROCA + INTERAÇÃO DIPOLAR

#importando funções e bibliotecas

from sympy.physics.matrices import Matrix
from sympy.physics.quantum import TensorProduct, Dagger
from sympy.physics.quantum.cg import CG
from sympy.physics.quantum.spin import JzKet
from sympy.core.containers import Tuple
from sympy import *
from sympy.core.numbers import Exp1
from tkinter import *
from tkinter import messagebox
from matplotlib import rcParams
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from collections import Counter, defaultdict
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

    def __init__(self, sinal_const_troca):

        self.sinal_const_troca = sinal_const_troca
        self.simbols = {'Momento do magnético do spin': [r'S_{A}', r'\mu_{0}'], 
                        'Número de dímeros': [r'S_{B}', 'N'], 
                        'Constante giromagnética': [r'S_{C}', 'g'], 
                        'Momento do campo magnético': [r'S_{D}', r'\mu_{B}'], 
                        'Constante de troca': [r'S_{E}', int((self.sinal_const_troca=='-'))*'|' + 'J' + int((self.sinal_const_troca=='-'))*'|'], 
                        'Constante de Boltzmann': [r'S_{F}', r'k_{B}'],
                        'Fator de Boltzmann': [r'S_{G}', 'β'],
                        'Temperatura': [r'S_{H}', 'T'],
                        'Spin total': [r'S_{I}', r'S_{i}'],
                        'Componente do spin total': [r'S_{J}', r'm_{i}'],
                        'Nível de energia': [r'S_{K}', r'E_{i}'],
                        'Degenerescência': [r'S_{L}', r'd_{i}'],
                        'Iteração do nível de energia': [r'S_{M}', 'i']}

    def CriarSimb(self, lista_especif):

        if lista_especif[0] in list(self.simbols.keys()): txt = self.simbols[lista_especif[0]][0]
        else: txt = lista_especif[0]

        simb = Symbol(txt, real=lista_especif[1][0], constant=lista_especif[1][1], positive=lista_especif[1][2], commutative=lista_especif[1][3])

        return simb
    
    def FormatArg(self, arg, lista_simbs_args_somas):

        for dict_simbs in lista_simbs_args_somas:

            lista_simb_args = list(dict_simbs.items())

            for simb_args in lista_simb_args: arg = arg.subs(simb_args[1], simb_args[0])

        return arg
    
    def DividirArg(self, arg): #Essa função separa o numerador e o denominador de uma expressão

        lista_args_num_arg, lista_args_den_arg = [], []

        if isinstance(arg, Pow) or not arg.args: arg = Mul(arg,1,evaluate=False)

        for arg_int in arg.args:

            if not arg_int.args and not isinstance(arg_int, Symbol):

                lista_args_num_arg = lista_args_num_arg + [arg_int.p]
                lista_args_den_arg = lista_args_den_arg + [arg_int.q]

            else: 

                if isinstance(arg_int, Pow) and arg_int.exp.is_negative: lista_args_den_arg = lista_args_den_arg + [Pow(arg_int.base, -arg_int.exp)]
                else: lista_args_num_arg = lista_args_num_arg + [arg_int]

        num_a = Mul(*lista_args_num_arg)
        den_a = Mul(*lista_args_den_arg)

        return (num_a, den_a)

    def MDC(self, arg1, arg2):
        
        num_arg1, den_arg1 = self.DividirArg(arg1)
        num_arg2, den_arg2 = self.DividirArg(arg2)
        
        num_fc = gcd(num_arg1, num_arg2)
        den_fc = gcd(den_arg1, den_arg2)

        return simplify(num_fc/den_fc)

    def Fatorar(self, arg):

        if isinstance(arg, Add):

            args_soma = Add.make_args(arg)
            args_soma = [Mul(*arg.args) if isinstance(arg, Mul) else arg for arg in args_soma]
            fator_comum = args_soma[0]

            for arg in args_soma: fator_comum = self.MDC(fator_comum, arg)

            if fator_comum!=1 and not any('Sum' in str(arg_int) for arg_int in fator_comum.args): 
                
                lista_arg_int_mod = [self.SimpPot(arg_int/fator_comum) for arg_int in arg.args]
                val_bl = not (any(isinstance(arg_int, Mul) and any(isinstance(arg_int_int, Pow) and arg_int_int.base.args for arg_int_int in arg_int.args) 
                          for arg_int in lista_arg_int_mod) or any(isinstance(arg_int, Pow) and arg_int.base.args for arg_int in lista_arg_int_mod))
                arg_mod = Mul(Add(*lista_arg_int_mod, evaluate=val_bl), fator_comum, evaluate=False)

            else: arg_mod = arg

        else: arg_mod = self.SinalSum(arg)

        return arg_mod
    
    def SimpPot(self, arg):

        if isinstance(arg, Mul):

            arg = Mul(*arg.args, evaluate=True)
        
            if any(isinstance(arg_int, Pow) for arg_int in arg.args):
            
                lista_arg_simbs_pot = []
                pots = []
                val_sinal = []

                for base, expo in arg.as_powers_dict().items():
                        
                    if base.is_negative: 

                        val_sinal = [-1]
                        lista_arg_simbs_pot = lista_arg_simbs_pot + [(-base, expo)]

                    else:
                        
                        if expo<0 and type(base)!=Exp1: lista_arg_simbs_pot = lista_arg_simbs_pot + [(1/base, -expo)]
                        else: lista_arg_simbs_pot = lista_arg_simbs_pot + [(base, expo)]

                dic_agrupado = defaultdict(list)
                
                for base, expo in lista_arg_simbs_pot: dic_agrupado[expo].append(base)
                lista_arg_simbs_pot = [(base, exp) for exp, base in dic_agrupado.items()] #Convertendo os itens do dicionário na lista de tuplas desejada
                pots = val_sinal + [Pow(Mul(*arg[0]), arg[1], evaluate=arg[1]==1 or isinstance(Mul(*arg[0]), Pow)) for arg in lista_arg_simbs_pot if Mul(*arg[0])!=1]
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

    def __init__(self, conj_spins, sinal_J, int_inter_abs):

        self.spins = conj_spins
        self.sinal_J = sinal_J
        self.int_inter_abs = int_inter_abs
        self.num_inter = len([int_inter for int_inter in self.int_inter_abs if int_inter>0]) + 1
        self.lista_propriedades = [('Energia interna', 'U'), 
                                   ('Entropia', 'S'), 
                                   ('Energia livre de Helmholtz', 'F'), 
                                   ('Calor especifico', 'c'), 
                                   ('Magnetização', 'M'),
                                   ('Susceptibilidade magnética','\chi')]
        self.lista_forma_expr = ['compacta', 'expandida']

    def Hamiltoniano(self): #ESSA FUNÇÃO CALCULA O HAMILTONIANO DO SISTEMA NA BASE ACOPLADA

        global const_J

        self.simb_vals = (True, True, True, True) #real = True, constant = True, positive = True, comutative = True
        self.var_vals = (True, False, True, True) #real = True, constant = False, positive = True, comutative = True
        self.expr = Expressões(self.sinal_J)
        const_J = self.expr.CriarSimb(['Constante de troca', self.simb_vals]) #Constante de acoplamento magnético
        
        #Criando as bases locais dos spins e a base acoplada para descrição do sistema

        bl_spin1 = Descrição('local', [self.spins[0]]) #base local {|s1,m1>} do spin 1
        bl_spin2 = Descrição('local', [self.spins[1]]) #base local {|s2,m2>} do spin 2
        self.ba_sistema = Descrição('acoplada', [self.spins[0], self.spins[1]]) #base acoplada {|s,m>} do sistema 

        #Construindo a representação dos operadores de spin na base produto tensorial {|s1,m1>⊗|s2,m2>} e na base acoplada {|s,m>}

        self.dim_spin1 = bl_spin1.dim_esp #Dimensão do espaço do spin 1
        self.dim_spin2 = bl_spin2.dim_esp #Dimensão do espaço do spin 2

        S1z_bl = TensorProduct(bl_spin1.RepMatricial('Sz'), eye(self.dim_spin2)) #componente z de S1 na base local
        S2z_bl = TensorProduct(eye(self.dim_spin1),bl_spin2.RepMatricial('Sz')) #componente z de S2 na base local
        S1p_bl = TensorProduct(bl_spin1.RepMatricial('S+'), eye(self.dim_spin2)) #operador de levantamento do spin 1 na base local
        S2p_bl = TensorProduct(eye(self.dim_spin1), bl_spin2.RepMatricial('S+')) #operador de levantamento do spin 2 na base local
        S1n_bl = TensorProduct(bl_spin1.RepMatricial('S-'), eye(self.dim_spin2)) #operador de abaixamento do spin 1 na base local
        S2n_bl = TensorProduct(eye(self.dim_spin1), bl_spin2.RepMatricial('S-')) #operador de abaixamento do spin 2 na base local
        S1x_bl = Rational('1/2')*(S1p_bl + S1n_bl) #componente x de S1 na base local
        S2x_bl = Rational('1/2')*(S2p_bl + S2n_bl) #componente x de S2 na base local
        S1y_bl = -I*Rational('1/2')*(S1p_bl - S1n_bl) #componente y de S1 na base local
        S2y_bl = -I*Rational('1/2')*(S2p_bl - S2n_bl) #componente y de S2 na base local
        self.Sz_ba = self.ba_sistema.RepMatricial('Sz')

        #Combinando as componentes dos spins

        prod_comp_z = S1z_bl*S2z_bl #produto das componentes z
        prod_desenv = S1x_bl*S2x_bl + S1y_bl*S2y_bl + prod_comp_z #desenvolvimento do produto S1*S2 

        #Fazendo a transformação dos operadores para a base acoplada

        transf_bl_ba = Transformação([('local', [bl_spin1.Estados(), bl_spin2.Estados()]), ('acoplada', self.ba_sistema.Estados())])

        prod_comp_z_ba = transf_bl_ba.OpBaseFinal(prod_comp_z) #Diagonalizando o produto S1z*S2z 
        comb_ops_ba = transf_bl_ba.OpBaseFinal(prod_desenv) #Diagonalizando o produto S1*S2

        #Hamiltoniano das interações

        H_hei = -int((self.sinal_J + '1'))*const_J*comb_ops_ba #Hamiltoniano de Heisenberg
        H_zmn = self.int_inter_abs[0]*const_J*self.Sz_ba #Hamiltoniano de Zeeman
        H_dip = self.int_inter_abs[1]*const_J*(prod_comp_z_ba - smp.Rational(1,3)*comb_ops_ba) #Hamiltoniano dipolar axial

        #Hamiltoniano total:

        H_inters = [H_hei, H_zmn, H_dip]
      
        return H_inters
    
    def FunçãoDePartição(self, forma): #ESSE MÉTODO CALCULA A FUNÇÃO DE PARTIÇÃO DO SISTEMA A PARTIR DO HAMILTONIANO

        β = self.expr.CriarSimb(['Fator de Boltzmann', self.var_vals])  #Fator beta (β = 1/(kT))
        E_i = self.expr.CriarSimb(['Nível de energia', self.simb_vals]) #Nível de energia
        d = self.expr.CriarSimb(['Degenerescência', self.simb_vals])  #Degenerescência dos níveis de energia
        i = self.expr.CriarSimb(['Iteração do nível de energia', self.simb_vals]) #índice simbólico

        H_inters = self.Hamiltoniano()
        self.H_total = H_inters[0] + H_inters[1] + H_inters[2]
        diag_H_h_abs = list(self.H_total.diagonal())
        deg_nvl = list(Counter(sorted(diag_H_h_abs)).items())
        self.lista_deg_nvl = [tupla[1] for tupla in deg_nvl for i in range(tupla[1])]

        if forma == self.lista_forma_expr[0]:

            self.exp_nvl = exp(-β*E_i)
            func_part = Sum(self.exp_nvl*d,(i,1,len(self.lista_deg_nvl)))

        else:

            self.exp_H = exp(-β*self.H_total) #Matriz exponencial do Hamiltoniano
            func_part = self.exp_H.trace() #Calculando o traço de exp(-β*H)
            
        return func_part

    def Propriedades(self, func, forma, var): #ESSE MÉTODO CALCULA AS PROPRIEDADES MAGNÉTICAS E TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO

        self.var_vals = (True, False, True, True)

        g = self.expr.CriarSimb(['Constante giromagnética', self.simb_vals])
        k = self.expr.CriarSimb(['Constante de Boltzmann', self.simb_vals]) #Constante de Boltzmann
        n = self.expr.CriarSimb(['Número de dímeros', self.simb_vals]) #Número de dímeros
        μ0 = self.expr.CriarSimb(['Momento do magnético do spin', self.simb_vals]) #Permeabilidade magnética do vácuo
        μB = self.expr.CriarSimb(['Momento do campo magnético', self.simb_vals]) #Permeabilidade magnética do vácuo
        S_i = self.expr.CriarSimb(['Spin total', self.simb_vals]) #Spin
        m = self.expr.CriarSimb(['Componente do spin total', self.simb_vals]) #Componente do spin total
        i = self.expr.CriarSimb(['Iteração do nível de energia', self.simb_vals]) #índice simbólico
        β = self.expr.CriarSimb(['Fator de Boltzmann', self.var_vals])  #Fator beta (β = 1/(kT))
        t = self.expr.CriarSimb(['Temperatura', self.var_vals])  #Variável de substituição

        log_func_part = log(self.FunçãoDePartição(forma)**n)

        #Funções termodinâmicas e magnéticas

        if forma==self.lista_forma_expr[0]:

            #Energia interna

            energia_interna = -diff(log_func_part, β)

            #Entropia reduzida

            entropia = k*(β*energia_interna + log_func_part)

            #Energia livre de Helmholtz reduzida

            energia_livre_H = -log_func_part/β

            #Calor específico

            calor_espec = -(k*β**2)*diff(energia_interna,β)/n

            #Magnetização reduzida

            magnetiz = -n*g*μB*Sum(m*self.exp_nvl, (i,1,self.ba_sistema.dim_esp))/self.FunçãoDePartição(forma)

            #Susceptibilidade magnética reduzida

            suscept_mag = Rational('1/3')*n*μ0*(g*μB)**2*β*Sum((2*S_i + 1)*(S_i + 1)*S_i*self.exp_nvl, (i,1,self.ba_sistema.dim_esp))/self.FunçãoDePartição(forma)

        else: 

            #Energia interna reduzida

            energia_interna = -diff(log_func_part,β)

            #Entropia reduzida

            entropia = simplify(k*β*energia_interna) + k*expand_log(log_func_part)
            #entropia = k*(β*simplify(energia_interna) + ln(self.FunçãoDePartição(forma)))

            #Energia livre de Helmholtz reduzida
            
            energia_livre_H = -log_func_part/β

            #Calor específico

            calor_espec = -(k*β**2)*simplify(diff(energia_interna,β))/n

            #Magnetização reduzida

            prod_Sz_exp = self.Sz_ba*self.exp_H
            magnetiz = -n*g*μB*prod_Sz_exp.trace()/self.FunçãoDePartição(forma)

            #Susceptibilidade magnética reduzida

            matriz_deg_nvl = Matrix([[self.lista_deg_nvl[i] if i==j else 0 for i in range(len(self.lista_deg_nvl))] for j in range(len(self.lista_deg_nvl))])
            S2_ba = self.ba_sistema.RepMatricial('S2') #operador S2 na base acoplada
            S_total = (S2_ba + Rational('1/4')*eye(self.ba_sistema.dim_esp))**Rational('1/2') - Rational('1/2')*eye(self.ba_sistema.dim_esp) #Matriz spin total
            comb_S2_exp = (2*S_total + eye(self.dim_spin1*self.dim_spin2))*S2_ba*self.exp_H*matriz_deg_nvl.inv() #expressão combinada de S2_ba e de exp_H
            suscept_mag = simplify(Rational('1/3')*n*μ0*(g*μB)**2*β*comb_S2_exp.trace()/self.FunçãoDePartição(forma))
        
        if func == self.lista_propriedades[0][0]: f =  energia_interna #Energia interna reduzida
        elif func == self.lista_propriedades[1][0]: f = entropia #Entropia reduzida
        elif func == self.lista_propriedades[2][0]: f = energia_livre_H #Energia livre de Helmholtz reduzida
        elif func == self.lista_propriedades[3][0]: f = calor_espec #Calor específico    
        elif func == self.lista_propriedades[4][0]: f = magnetiz #Magnetização reduzida
        else: f = suscept_mag #Susceptibilidade magnética reduzida

        if var == 'T': f = f.subs(β,1/(k*t))

        # if forma==self.lista_forma_expr[0]: expr = self.expr.ReescrevExpr(f)
        # else: expr = [f, []]

        expr = self.expr.ReescrevExpr(f)

        return expr
        
    # def limite_propriedade(func_entrada, valor_limite): #ESSA FUNÇÃO CALCULA O LIMITE DE UMA FUNÇÃO DENSIDADE

    #     if func_entrada[0] == 'entropia_reduzida': func = func_entrada[1]/k
    #     elif func_entrada[0] == 'magnetizacao_reduzida': func = func_entrada[1]/(g*μB)
    #     elif func_entrada[0] == 'susceptibilidade_magnetica_reduzida': func = func_entrada[1]/(β*(g*μB)**2)
    #     else: func = func_entrada[1]

    #     lim_func = limit(func,β,valor_limite)

    #     return lim_func

class Descrição:

    def __init__(self, base, conj_spins):

        self.base = base
        self.bool = self.base=='acoplada'
        self.lista_spins = conj_spins
        self.num_spins = len(conj_spins)
        self.dim_esp = prod([2*spin + 1 for spin in self.lista_spins])
        self.obs_comp = ['S2', 'Sz']
        
    def Estados(self):

        spin_min = np.diff([0] + sorted(self.lista_spins[0:self.bool+1]))[-1]
        spin_max = sum([spin for spin in self.lista_spins])
        val_spins = self.lista_spins + [spin_max for i in range(self.num_spins)]
        lista_estados = []

        while val_spins[-2] >= spin_min:

            min_comp_z, max_comp_z = -val_spins[-2*self.bool], val_spins[-2*self.bool] - 1

            while val_spins[-1] >= min_comp_z:

                estado_ket = JzKet(str(val_spins[-2]), str(val_spins[-1]))
                lista_estados.append(estado_ket)
                val_spins[-1] = val_spins[-1] - 1

            val_spins[-2], val_spins[-1] = val_spins[-2] - 1, max_comp_z

        return lista_estados

    def DadoSpin(self, dado, estado):

        ℏ = 1  #Constante reduzida de Planck
        dado_spin = (int(not self.dados.index(dado))*estado.j + self.dados.index(dado)*estado.m)*ℏ

        return dado_spin
    
    def Autovalor(self, operador, estado):

        self.dados = ['momento_angular', 'projeção_z']
        bool1 = operador not in self.obs_comp
        bool2 = operador=='Sz'
        bool3 = '-' in operador
        auto_valor = (sum([(-1)**j*prod([self.DadoSpin(self.dados[bool2 + j], estado) + i*(-1)**(bool3*j) 
                     for i in range(2-bool2)]) for j in range(bool1+1)]))**Rational(str(1 - bool1/2))
        
        return auto_valor
    
    def RepMatricial(self, operador):

        bool1 = '+' in operador
        bool2 = '-' in operador
        ests = self.Estados()                
        matriz_op = Matrix([[self.Autovalor(operador, ests[col])*(Dagger(ests[lin])*(ests + [JzKet(0,0)])[col-bool1+bool2]).doit() 
                    for col in range(len(ests))] for lin in range(len(ests))])
        return matriz_op

class Transformação:

    def __init__(self, transf):

        self.transf = transf #[('base_inicial', lista_base_inicial), ('base_final', lista_base_final)]

    def CoefCG(self, estados_bl, estado_ba):

        self.estados_bl = estados_bl
        self.estado_ba = estado_ba

        spin1 , comp_z_spin1 = self.estados_bl[0].j , self.estados_bl[0].m
        spin2 , comp_z_spin2 = self.estados_bl[1].j , self.estados_bl[1].m
        spin_total , comp_z_spin_tot = self.estado_ba.j , self.estado_ba.m
        coef_CG = CG(j1=spin1, m1=comp_z_spin1, j2=spin2, m2=comp_z_spin2, j3=spin_total, m3=comp_z_spin_tot).doit()

        return coef_CG
    
    def MatrizTransf(self):

        transf = [dado for dados_spin in self.transf for dado in dados_spin]
        base_local_spin1 = transf[transf.index('local')+1][0]
        base_local_spin2 = transf[transf.index('local')+1][1]
        base_acoplada = transf[transf.index('acoplada')+1]
        #base_local = [[(est_spin1, est_spin2) for est_spin2 in base_local_spin2] for est_spin1 in base_local_spin1]

        MatrizTransf = Matrix([[self.CoefCG([est_spin1_bl, est_spin2_bl], est_base_ba) for est_spin1_bl in base_local_spin1 for est_spin2_bl 
                       in base_local_spin2] for est_base_ba in base_acoplada])

        return MatrizTransf
    
    def OpBaseFinal(self, rep_op_inicial):

        self.operador = rep_op_inicial
        matriz_transf = self.MatrizTransf()
        transp_transf = matriz_transf.transpose()
        val_bool = 'local' in self.transf[0]
        rep_oper_final = (int(val_bool)*matriz_transf + int(not val_bool)*transp_transf)*self.operador*(int(not val_bool)*matriz_transf
                        + int(val_bool)*transp_transf)

        return rep_oper_final 

class Resultados:

    def __init__(self, sistema):

        self.sistema = sistema
        self.lista_resultados = [['Hamiltoniano', 'Diagrama de energias'],['Equações', 'Gráficos']]

    def DadosSistema(self):

        self.inters = [bool(self.sistema.int_inter_abs[0]), bool(self.sistema.int_inter_abs[1])]
        H_inters = self.sistema.Hamiltoniano()

        #Fazendo todas combinações possíveis das interações
        
        H_h = H_inters[0]
        H_hz = H_inters[0] + H_inters[1]
        H_hd = H_inters[0] + H_inters[2]
        self.H_hdz = H_inters[0] + H_inters[1] + H_inters[2]

        #Extraindo a diagonal principal das matrizes das interações em valores absolutos 

        diag_H_h_abs = list(H_h.diagonal()/const_J) #Diagonal principal hamiltoniano de Heisenberg
        diag_H_hz_abs = list(H_hz.diagonal()/const_J) #Diagonal principal hamiltoniano de Heisenberg + Zeeman
        diag_H_hd_abs = list(H_hd.diagonal()/const_J) #Diagonal principal hamiltoniano de Heisenberg + Dipolar
        diag_H_hdz_abs = list(self.H_hdz.diagonal()/const_J) #Diagonal principal hamiltoniano de Heisenberg + Dipolar + Zeeman

        self.lista_combs_inters = [diag_H_h_abs, diag_H_hz_abs, diag_H_hd_abs, diag_H_hdz_abs]

        #Construindo a matriz das diagonais

        if self.inters == [False, False]: self.energ_comb_inter = [diag_H_h_abs]
        elif self.inters == [True, False]: self.energ_comb_inter = [diag_H_h_abs, diag_H_hz_abs]
        elif self.inters == [False, True]: self.energ_comb_inter = [diag_H_h_abs, diag_H_hd_abs]
        else: self.energ_comb_inter = [diag_H_h_abs, diag_H_hd_abs, diag_H_hdz_abs]

        self.lista_energias = [energia for energias_inter in self.energ_comb_inter for energia in energias_inter]

        #Fazendo a contagem dos elementos das diagonais

        self.niv_deg_inter = [list(Counter(sorted(energias_inter)).items()) for energias_inter in self.energ_comb_inter]
        self.num_inter = len(self.niv_deg_inter)

        self.base_acoplada = Descrição('acoplada', self.sistema.spins)
        
    def AjusteDiag(self): 

        #Parâmetros de ajuste do diagrama

        self.marg_hori_diag = 0.00 #Margem horizontal do diagrama
        self.marg_base_diag = 0.15 #Margem da base do diagrama
        self.marg_topo_diag = 0.05 #Margem da altura do diagrama
        self.min_x, self.max_x = 0, 10 #Limites de plotagem para o eixo x
        self.fator_ajuste = 1 + float(1/len(self.niv_deg_inter[self.sistema.num_inter-1])) #Fator de ajuste de expansão vertical

        self.min_energia = float(min(self.lista_energias)) #Mínimo de energia
        self.max_energia = float(max(self.lista_energias)) #Máximo de energia
        self.dif_x = self.max_x - self.min_x #Diferença entre os limites do eixo x
        self.dif_energia = self.max_energia - self.min_energia #Diferença entre a energia máxima e a energia mínima

        self.lar_colunas = 0.15*self.dif_x #Largura das colunas
        self.esp_colunas = 1.1*self.lar_colunas #Espaçamento entre as colunas
        self.lar_lin_nivel = 8.0*self.lar_colunas/self.base_acoplada.dim_esp #largura relativa da linha dos níveis de energia
        self.tam_txt_nvl = 35*self.lar_colunas//self.base_acoplada.dim_esp #Tamanho da fonte das labels de energia
        self.transp_fd_nvl = 0.7 #transparência do fundo do nível de energia
        self.cor_fd_nvl = '#010212' #cor do fundo de texto dos níveis
        self.mar_txt_nvl = 0.57*self.lar_colunas #Margem horizontal das labels de energia em relação às linhas de nível
        self.tam_txt_dif_ener = 35*self.lar_colunas//self.base_acoplada.dim_esp #Tamanho da fonte das diferenças de energia
        self.transp_fd_dif_nvl = 0.00 #transparência do fundo da diferença de energia
        self.cor_fd_dif_nvl = '#010a1c' #cor do fundo de texto da diferença dos níveis
        self.mar_txt_lin_vert = 0.03*self.lar_colunas #Margem do texto das diferenças de energia em relação à linha vertical
        self.tam_txt_est = 35*self.lar_colunas//self.base_acoplada.dim_esp  #Tamanho da fonte das labels dos estados
        self.cor_bd_fd_est = 'none' #cor da borda de fundo do texto
        self.transp_fd_est = 0.0 #transparência do fundo dos estados
        self.mar_txt_est = 0.005*(self.tam_txt_est**(0.5))*self.dif_energia #Margem horizontal das labels de estados em relação às linhas de nível
        self.cor_texto_est = 'white' #cor do texto dos diagramas
        self.tam_fundo_txt = 0.5 #tamanho do fundo do texto
        self.lar_lin_trac = 0.5*self.esp_colunas #largura das linhas tracejadas
        self.cor_lin_trac = '#858585' #cor da linha tracejada
        self.tam_traço = 8.0*self.lar_lin_trac #Comprimento dos traços das linhas tracejadas 
        self.esp_traço = 6.0*self.lar_lin_trac #Espaçamento dos traços das linhas tracejadas
        self.lar_seta_vert = 0.07*self.lar_colunas #largura das linhas verticais
        self.cor_seta_vert = '#858585' #cor da linha vertical
        self.mar_seta_vert = 0.01*self.dif_energia #Margem da setas de diferença de energia em relação às linhas de nível
        self.lar_ponta_seta = 0.015*self.dif_energia #Largura da ponta das setas
        self.alt_ponta_seta = 0.025*self.lar_colunas #Altura da ponta das setas
        self.lar_lin_ind_en = 0.8*self.esp_colunas
        self.tam_trac_ind_en = 3.0*self.lar_lin_trac #Comprimento dos traços das linhas indicadoras de energia
        self.esp_trac_ind_en = 2.0*self.lar_lin_trac #Espaçamento dos traços das linhas indicadoras de energia

        #Cor das linhas de nível

        self.cor_lin_nvl = ['#bff4ff', #Heisenberg
                            '#ffbfbf', #Heisenberg + Zeeman ou Heisenberg + Dipolar
                            '#bfffc2'] #Heisenberg + Dipolar + Zeeman
        
        #Cor da fonte das labels de energia

        self.cor_txt_nvl = ['#bff4ff', #Heisenberg
                            '#ffbfbf', #Heisenberg + Zeeman ou Heisenberg + Dipolar
                            '#bfffc2'] #Heisenberg + Dipolar + Zeeman

        #Legenda das colunas

        self.legenda = ["H", #Heisenberg
                        "H + Z", #Heisenberg + Zeeman
                        "H + D", #Heisenberg + Dipolar
                        "H + D + Z"] #Heisenberg + Dipolar + Zeeman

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

        self.tam_texto_H = 90//self.base_acoplada.dim_esp #Tamanho da fonte do Hamiltoniano
        self.cor_texto_H = 'white' #Cor da fonte do Hamiltoniano

        self.cor_fd_H = '#010212' #Cor do fundo do Hamiltoniano
        self.cor_bd_fd_H = 'none' #Cor da borda de fundo do Hamiltoniano
        self.transp_fd_H = 0.7 #Transparência do fundo do Hamiltoniano

        self.marg_hori_expr = 0.3 #Margem horizontal da janela das expressões matemáticas
        self.marg_base_expr = 0.2 #Margem da base da janela das expressões matemáticas
        self.marg_topo_expr = 0.05 #Margem do topo da janela das expressões matemáticas
        
        #Tamanho do texto das expressões

        self.tam_texto_expr = [(15, 15), #Energia interna reduzida
                               (15, 15), #Entropia reduzida
                               (15, 15), #Energia livre de Helmholtz reduzida
                               (11, 15), #Calor específico
                               (15, 15),  #Magnetização
                               (15, 15)] #Susceptibilidade magnética reduzida
        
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

    def LinhasNiveis(self):

        for col in self.niv_deg_inter:

            x_inicial = (self.min_x + self.max_x + (2*self.niv_deg_inter.index(col)-self.num_inter)*self.lar_colunas + 
                        (2*self.niv_deg_inter.index(col) - self.num_inter + 1)*self.esp_colunas)/2
            x_final = x_inicial + self.lar_colunas
            x_med = (x_inicial + x_final)/2
            
            for lin in range(len(col)):

                nvl = col[lin][0]
                nivel_coords_x = [x_inicial, x_final]
                nivel_coords_y = [nvl, nvl]
                str_tex_not_nvl = "E_" + str(lin + 1)
                str_tex_nvl = self.ExpressãoTeX([self.lista_resultados[0][1], (str_tex_not_nvl + ' = ', [col[lin][0]*const_J, []])])
                estados_ba = self.base_acoplada.Estados()
                ests = [estados_ba[dado[0]] for dado in list(enumerate(self.energ_comb_inter[self.niv_deg_inter.index(col)])) if dado[1]==col[lin][0]]
                str_latex_est = self.ExpressãoTeX([self.lista_resultados[0][1], ('', [ests, []])]).replace('\left[','').replace(r'\right]','')

                self.eixos_dado_en.plot(nivel_coords_x, nivel_coords_y, marker = None, color = self.cor_lin_nvl[self.niv_deg_inter.index(col)], 
                                        linewidth = self.lar_lin_nivel)
                self.eixos_dado_en.text(x_med - self.mar_txt_nvl, nvl, str_tex_nvl, fontsize=self.tam_txt_nvl, fontweight='bold', 
                                        color = self.cor_txt_nvl[self.niv_deg_inter.index(col)], ha='right', va='center', bbox=dict(facecolor=self.cor_fd_nvl, 
                                        edgecolor=self.cor_bd_fd_est, boxstyle='round,pad='+str(self.tam_fundo_txt), alpha=self.transp_fd_nvl))
                self.eixos_dado_en.text(x_med, nvl + self.mar_txt_est, str_latex_est, fontsize=self.tam_txt_est, fontweight='bold', 
                                        color = self.cor_texto_est, ha='center', va='bottom', bbox=dict(facecolor=self.cor_fd_txt, edgecolor=self.cor_bd_fd_est, 
                                        boxstyle='round,pad='+str(self.tam_fundo_txt), alpha=self.transp_fd_est))

            self.eixos_dado_en.text(x_med/self.dif_x, self.rely_leg_cols, self.legenda[self.lista_combs_inters.index(self.energ_comb_inter[self.niv_deg_inter.index(col)])], 
                                    fontsize = self.tam_leg_cols, fontweight='bold', color = self.cor_leg_col, ha='center', va='center', bbox=dict(facecolor=self.cor_fd_leg_col, 
                                    edgecolor=self.cor_bd_fd_est, boxstyle='round,pad='+str(self.tam_fundo_txt), alpha=self.transp_fd_leg_col), transform=fig_dado_en.transFigure)

    def LinhasTracejadas(self):

        self.num_inter = len(self.niv_deg_inter)

        for col in range(self.num_inter - 1):

            linha1_x_inicial = (self.min_x + self.max_x + (2*col - self.num_inter + 2)*self.lar_colunas + (2*col - self.num_inter + 1)*self.esp_colunas)/2
            linha1_x_final = linha1_x_inicial + self.esp_colunas/2
            linha2_x_inicial = linha1_x_final
            linha2_x_final = linha2_x_inicial + self.esp_colunas/2

            for lin in range(len(self.energ_comb_inter[col])):

                linha1_coord_x = [linha1_x_inicial, linha1_x_final]
                linha1_coord_y = [self.energ_comb_inter[col][lin], self.energ_comb_inter[col+1][lin]]
                linha2_coord_x = [linha2_x_inicial, linha2_x_final]
                linha2_coord_y = [self.energ_comb_inter[col+1][lin], self.energ_comb_inter[col+1][lin]]

                linha1, = self.eixos_dado_en.plot(linha1_coord_x, linha1_coord_y, color = self.cor_lin_trac, linestyle='--', linewidth = self.lar_lin_trac)
                linha2, = self.eixos_dado_en.plot(linha2_coord_x, linha2_coord_y, color = self.cor_lin_trac, linestyle='--', linewidth = self.lar_lin_trac)
                linha1.set_dashes([self.tam_traço, self.esp_traço, 0, 0])
                linha2.set_dashes([self.tam_traço, self.esp_traço, 0, 0])
                
    def LinhasVerticais(self):

        for col in self.niv_deg_inter:

            linha_x_inicial = (self.min_x + self.max_x + (2*self.niv_deg_inter.index(col) - self.num_inter + 2)*self.lar_colunas + (2*self.niv_deg_inter.index(col) 
                                - self.num_inter + 1)*self.esp_colunas)/2
            linha_x_final = linha_x_inicial

            for lin in range(len(col)-1):

                med_niv_energ = (col[lin+1][0] + col[lin][0])/2
                dif_niv_energ = col[lin+1][0] - col[lin][0]
                str_tex_dif = self.ExpressãoTeX([self.lista_resultados[0][1], ('', [dif_niv_energ*const_J, []])]) 
                    
                self.eixos_dado_en.arrow(linha_x_final, med_niv_energ, 0, float(abs(dif_niv_energ/2)) - self.mar_seta_vert, length_includes_head=True, 
                                head_width=self.alt_ponta_seta, head_length=self.lar_ponta_seta, linewidth=self.lar_seta_vert, color=self.cor_seta_vert)
                self.eixos_dado_en.arrow(linha_x_final, med_niv_energ, 0, -float(abs(dif_niv_energ/2)) + self.mar_seta_vert, length_includes_head=True, 
                                head_width=self.alt_ponta_seta, head_length=self.lar_ponta_seta, linewidth=self.lar_seta_vert, color=self.cor_seta_vert)
                self.eixos_dado_en.text(linha_x_inicial + self.mar_txt_lin_vert, med_niv_energ, str_tex_dif, fontsize=self.tam_txt_dif_ener, fontweight='bold', 
                                color = self.cor_texto_est, ha='left', va='center', bbox=dict(facecolor=self.cor_fd_dif_nvl, edgecolor=self.cor_bd_fd_est, 
                                boxstyle='round,pad='+str(self.tam_fundo_txt), alpha=self.transp_fd_dif_nvl))
    
    def ExpressãoTeX(self, expr):

        rcParams['text.usetex'] = True

        self.lista_nome_simbs = list(Expressões(self.sistema.sinal_J).simbols.values())

        if expr[0]==self.lista_resultados[0][1] or expr[0]==self.lista_resultados[1][0]: #Se a expressão for uma equação

            str_latex_expr = (r"\begin{eqnarray*}" + expr[1][0] + sp.latex(expr[1][1][0]) + r"\end{eqnarray*}")

            for dict_simbs in expr[1][1][1]:

                lista_simb_args = list(dict_simbs.items())

                for simb_args in lista_simb_args: 
                    
                    arg_soma = sp.latex(simb_args[0])
                    str_latex_expr = str_latex_expr.replace(int(arg_soma[0]=='-')*'+ ' + str(simb_args[1]), arg_soma)

            for nome_simb in self.lista_nome_simbs: str_latex_expr = str_latex_expr.replace(nome_simb[0], nome_simb[1])

            str_latex_expr = str_latex_expr.replace('\cdot','').replace('log','ln')

            parenteses = [[ind, car] for ind, car in list(enumerate(str_latex_expr)) if car==')' or car=='('][2:]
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

            str_latex_expr = '$' + expr[1][0] + '=' + sp.latex(expr[1][1][0]) + '$'
            str_latex_expr = str_latex_expr.replace(r'\begin{matrix}',r'\begin{matrix}' + '{'+ self.base_acoplada.dim_esp*'c'+ '}')
            str_latex_expr = str_latex_expr.replace('matrix','array')
            
            for nome_simb in self.lista_nome_simbs: str_latex_expr = str_latex_expr.replace(nome_simb[0], nome_simb[1])
        
        return str_latex_expr

    def PlotDiagrama(self, dado):

        global fig_dado_en

        self.DadosSistema()

        try: fig_dado_en
        except NameError: fig_dado_en = None

        if fig_dado_en is not None: plt.close(fig_dado_en)

        if dado==self.lista_resultados[0][0]:

            self.AjusteExpr()

            expr_tex_H = self.ExpressãoTeX([self.lista_resultados[0][0],('H', [self.H_hdz ,[]])])

            fig_dado_en = plt.figure(figsize=(6,6), dpi=100)
            fig_dado_en.subplots_adjust(left=self.marg_hori_expr, right=1-self.marg_hori_expr, top=1-self.marg_topo_expr, bottom=self.marg_base_expr)
            fig_dado_en.set_facecolor('#010a1c')

            self.eixos_dado_en = fig_dado_en.add_subplot(111)
            self.eixos_dado_en.axis('off') #Desativando eixos
            self.eixos_dado_en.text(0.5, 0.5, expr_tex_H, fontsize=self.tam_texto_H, fontweight='bold', color = self.cor_texto_H, ha='center', 
                                    va='center', bbox=dict(facecolor=self.cor_fd_H, edgecolor=self.cor_bd_fd_H, boxstyle='round,pad=0.5', 
                                    alpha=self.transp_fd_H), transform=fig_dado_en.transFigure)

        else:

            self.AjusteDiag()

            med_energia = (self.min_energia + self.max_energia)/2
            dif_ener_expand = self.fator_ajuste*self.dif_energia

            fig_dado_en = plt.figure(figsize=(6, 6), dpi=100)
            fig_dado_en.subplots_adjust(left=self.marg_hori_diag, right=1-self.marg_hori_diag, top=1-self.marg_topo_diag, bottom=self.marg_base_diag)
            fig_dado_en.set_facecolor('#010a1c')
            self.eixos_dado_en = fig_dado_en.add_subplot(111)
            self.eixos_dado_en.axis('off') #Desativando eixos
            self.eixos_dado_en.set_xlim(self.min_x, self.max_x)
            self.eixos_dado_en.set_ylim(med_energia-dif_ener_expand/2, med_energia+dif_ener_expand/2)

            self.LinhasNiveis()
            self.LinhasTracejadas()
            self.LinhasVerticais()

            fig_dado_en.tight_layout()

    def PlotEquação(self, func):

        global fig_eq

        self.AjusteExpr()

        forma = 'compacta'
        expr = self.sistema.Propriedades(func[0], forma, 'T')
        expr_tex = self.ExpressãoTeX([self.lista_resultados[1][0], (func[1] + '(T)' + '=', expr)])

        try: fig_eq
        except NameError: fig_eq = None

        if fig_eq is not None: plt.close(fig_eq)

        fig_eq = Figure(figsize=(6,6), dpi=100)
        fig_eq.subplots_adjust(left=self.marg_hori_expr, right=1-self.marg_hori_expr, top=1-self.marg_topo_expr, bottom=self.marg_base_expr)
        fig_eq.set_facecolor('#010a1c')

        eixos_eq = fig_eq.add_subplot(111)
        eixos_eq.axis('off') #Desativando eixos
        eixos_eq.text(0.5, 0.5, expr_tex, fontsize=self.tam_texto_expr[self.sistema.lista_propriedades.index(func)][int(forma!=self.sistema.lista_forma_expr[0])], 
                      fontweight='bold', color = self.cor_texto_expr, ha='center', va='center', bbox=dict(facecolor=self.cor_fd_expr, 
                      edgecolor=self.cor_bd_fd_expr, boxstyle='round,pad=0.5', alpha=self.transp_fd_expr), transform=fig_eq.transFigure)

    def PlotGrafico(self, func): #Essa função plota os gráficos das quantidades magnéticas e termodinâmicas do sistema

        global fig_graf

        self.AjusteGraf()

        try: fig_graf
        except NameError: fig_graf = None

        if fig_graf is not None: plt.close(fig_graf)

        self.simb_vals = (True, True, True, True) #real = True, constant = True, positive = True, comutative = True
        self.var_vals = (True, False, True, True) #real = True, constant = False, positive = True, comutative = True

        expr = Expressões(self.sistema.sinal_J)

        g = expr.CriarSimb(['Constante giromagnética', self.simb_vals])
        k = expr.CriarSimb(['Constante de Boltzmann', self.simb_vals]) #Constante de Boltzmann
        n = expr.CriarSimb(['Número de dímeros', self.simb_vals]) #Número de dímeros
        μ0 = expr.CriarSimb(['Momento do magnético do spin', self.simb_vals]) #Permeabilidade magnética do vácuo
        μB = expr.CriarSimb(['Momento do campo magnético', self.simb_vals]) #Permeabilidade magnética do vácuo
        β = expr.CriarSimb(['Fator de Boltzmann', self.var_vals])  #Fator beta (β = 1/(kT))
        t = expr.CriarSimb(['Temperatura', self.var_vals])  #Variável de substituição
        x = expr.CriarSimb(['x', self.var_vals])

        # expres = Expressões(self.sistema.sinal_J)
        
        const_mul = [n*const_J, n*k, n*const_J, k/const_J, n*g*μB, n*(g*μB)**2/k*t]

        #expr_graf = self.sistema.Propriedades(func[0], 'expandida', 'T')[0]

        #expr_graf = expr_graf.subs(t, const_J*x/k)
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

        self.diam_checkbox = 18 #diâmetro do checkbox
        self.marg_lbl_canva_x = 10 #margem da primeira label em relação à borda esquerda
        self.marg_cb_canva_y = 8 #margem do checkbox em relação à borda superior do canva
        self.marg_cb_lbl = 10 #margem do checkbox em relação à label seguinte
        self.marg_lbl_cb = 0 #Margem das labels em relação aos respectivos checkboxes

        self.alt_bsetas = 15
        self.marg_bsetas = 240
        self.rely_tit_graf = -0.1
        self.rely_tit_diag = -0.1
        self.rely_canva_bs = 0.05

        self.cor_lin_ext_setas = '#6c788c' #Cor da linha externa das setas
        self.lar_lin_ext_setas = 1.0

        self.cor_setas = 'white'

    def Widgets(self):

        self.ConfigInterface()

        #Frames

        frame_input = Frame(self.janela, bd=4, bg=self.cor_ctrle_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_cdado = Frame(self.janela, bd=4, bg=self.cor_ctrle_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_cplot = Frame(self.janela, bd=4, bg=self.cor_ctrle_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_exprs = Frame(self.janela, bd=4, bg=self.cor_dados_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)
        self.frame_plots = Frame(self.janela, bd=4, bg=self.cor_dados_frames, highlightbackground=self.cor_borda_frames, highlightthickness=self.larg_borda_frames)

        rely_frame_input = self.marg_frames_y
        rely_frame_grafs = self.alt_frame_input + self.marg_frames_y + self.marg_dados_frams

        frame_input.place(relx = self.marg_frames_x, rely = rely_frame_input, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_input)
        self.frame_plots.place(relx = self.marg_frames_x, rely = rely_frame_grafs, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_plots[0])
        
        #Labels entradas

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

        #Posicionando as labels 
        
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

        #Posicionando as entradas

        self.entr_spin1.place(relx = relx_entr_spin1, rely = self.marg_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)
        self.entr_spin2.place(relx = relx_entr_spin2, rely = self.marg_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)
        self.entr_int_zmn.place(relx = relx_entr_int_zmn, rely = self.marg_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)
        self.entr_int_dip.place(relx = relx_entr_int_dip, rely = self.marg_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)

        #Checkboxes e labels

        self.canva_checkbox = Canvas(self.janela, width = 50, height = 50, bg=self.cor_ctrle_frames, highlightthickness = 0)

        lbl_J_pos = Label(self.canva_checkbox, text="J > 0: ", bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold'))
        lbl_J_neg = Label(self.canva_checkbox, text="J < 0: ", bg=self.cor_ctrle_frames, fg=self.cor_labels, font=(self.font_labels,self.tam_labels,'bold'))

        larg_J_pos = lbl_J_pos.winfo_reqwidth()
        larg_J_neg = lbl_J_neg.winfo_reqwidth()

        larg_canva_cb = 2*(self.marg_lbl_canva_x + self.diam_checkbox + self.marg_lbl_cb) + larg_J_pos + larg_J_neg + self.marg_cb_lbl #Largura do canva
        alt_canva_cb = 2*self.marg_cb_canva_y + self.diam_checkbox #Altura do canva
        relx_canva_cb = relx_entr_int_dip + self.lar_entradas + self.marg_cvcb_entr #posição relativa x do canva
        
        lbl_J_pos.place(relx = self.marg_lbl_canva_x/larg_canva_cb, rely = 0.20)
        lbl_J_neg.place(relx = 1 - (self.marg_lbl_canva_x + self.diam_checkbox + self.marg_lbl_cb + larg_J_neg)/larg_canva_cb, rely = 0.20)
        
        self.canva_checkbox.config(width = larg_canva_cb, height = alt_canva_cb) #Alterando as dimensões do canva checkbox após ser criado
        self.canva_checkbox.place(relx = relx_canva_cb, rely = self.rely_cvcb) #Posicionando o canva checkbox na janela

        x_esq_1, y_esq_1  = self.marg_lbl_canva_x + larg_J_pos + self.marg_lbl_cb, self.marg_cb_canva_y #coordenadas do ponto esquerdo do checkbox 1
        x_dir_1, y_dir_1 = x_esq_1 + self.diam_checkbox, y_esq_1 + self.diam_checkbox #coordenadas do ponto direito do checkbox 1 

        x_esq_2, y_esq_2 = x_dir_1 + self.marg_cb_lbl + larg_J_neg + self.marg_lbl_cb, y_esq_1 #coordenadas do ponto esquerdo checkbox 2
        x_dir_2, y_dir_2 = x_esq_2 + self.diam_checkbox, y_dir_1 #coordenadas do ponto direito do checkbox 2

        self.coords_checkboxes = [(x_esq_1, y_esq_1, x_dir_1, y_dir_1), (x_esq_2, y_esq_2, x_dir_2, y_dir_2)] 

        self.val_logico_cb = [False, False]

        self.canva_checkbox.bind("<Button-1>", self.SelecionarCB)

        self.MarcarCB()

        #Botão input

        relx_bot = relx_canva_cb + larg_canva_cb/self.lar_jan_pxls + self.marg_botao_cb

        bt_gerar = Button(frame_input, text="Calcular", bd=3, bg='white', fg='black', font=('verdana',8,'bold'), 
                          command=self.Input)
        
        bt_gerar.place(relx = relx_bot, rely = self.marg_lbl_finput_y, relwidth=self.larg_bot_input, relheight=self.alt_bot_input)

        #Botões setas

        self.canva_setas_diagr = Canvas(self.frame_cdado, width = 200, height = self.alt_bsetas + 2*self.lar_lin_ext_setas, bg=self.cor_ctrle_frames, highlightthickness = 0)
        self.canva_setas_grafs = Canvas(self.frame_cplot, width = 200, height = self.alt_bsetas + 2*self.lar_lin_ext_setas, bg=self.cor_ctrle_frames, highlightthickness = 0)

        self.lbl_tit_diag = Label(self.canva_setas_diagr, text = '', bg=self.cor_ctrle_frames, fg=self.cor_labels, 
                       font=(self.font_labels,self.tam_labels,'bold'))
        self.lbl_tit_plot = Label(self.canva_setas_grafs, text = '', bg=self.cor_ctrle_frames, fg=self.cor_labels, 
                       font=(self.font_labels,self.tam_labels,'bold'))
        
        larg_bseta = ((3**1/2)/2)*self.alt_bsetas
        self.larg_canva_bs = 2*larg_bseta + self.marg_bsetas
        lrel_canva_bs = self.larg_canva_bs/self.lar_tela_pxls
        relx_canva_bs = (1 - lrel_canva_bs)/2

        self.lrel_lbl_diag = self.lbl_tit_diag.winfo_reqwidth()/self.larg_canva_bs
        self.lrel_lbl_plot = self.lbl_tit_plot.winfo_reqwidth()/self.larg_canva_bs

        self.canva_setas_diagr.config(width = self.larg_canva_bs)
        self.canva_setas_grafs.config(width = self.larg_canva_bs)

        self.canva_setas_diagr.place(relx = relx_canva_bs, rely = self.rely_canva_bs)
        self.canva_setas_grafs.place(relx = relx_canva_bs, rely = self.rely_canva_bs)

        self.lbl_tit_diag.place(relx = (1 - self.lrel_lbl_diag)/2, rely = self.rely_tit_diag)
        self.lbl_tit_plot.place(relx = (1 - self.lrel_lbl_diag)/2, rely = self.rely_tit_graf)

        x_esq_1, y_esq_1 = 0, self.alt_bsetas/2 + self.lar_lin_ext_setas
        x_inf_1, y_inf_1 = x_esq_1 + larg_bseta, y_esq_1 - self.alt_bsetas/2 - self.lar_lin_ext_setas
        x_sup_1, y_sup_1 = x_esq_1 + larg_bseta, y_esq_1 + self.alt_bsetas/2 + self.lar_lin_ext_setas

        x_dir_2, y_dir_2 = self.larg_canva_bs, self.alt_bsetas/2 + self.lar_lin_ext_setas
        x_inf_2, y_inf_2 = x_dir_2 - larg_bseta, y_dir_2 - self.alt_bsetas/2 - self.lar_lin_ext_setas
        x_sup_2, y_sup_2 = x_dir_2 - larg_bseta, y_dir_2 + self.alt_bsetas/2 + self.lar_lin_ext_setas

        pts_seta_esq = (x_esq_1, y_esq_1, x_inf_1, y_inf_1, x_sup_1, y_sup_1)
        pts_seta_dir = (x_dir_2, y_dir_2, x_inf_2, y_inf_2, x_sup_2, y_sup_2)
        
        self.seta_esq_diag = self.canva_setas_diagr.create_polygon(pts_seta_esq, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas)
        self.seta_dir_diag = self.canva_setas_diagr.create_polygon(pts_seta_dir, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas)

        self.seta_esq_graf = self.canva_setas_grafs.create_polygon(pts_seta_esq, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas)
        self.seta_dir_graf = self.canva_setas_grafs.create_polygon(pts_seta_dir, fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas)

        self.canva_setas_diagr.tag_bind(self.seta_esq_diag, '<ButtonPress-1>', self.PressSetaEsqDado)
        self.canva_setas_diagr.tag_bind(self.seta_esq_diag, '<ButtonRelease-1>', self.SoltarSetaEsqDado)

        self.canva_setas_diagr.tag_bind(self.seta_dir_diag, '<ButtonPress-1>', self.PressSetaDirDado)
        self.canva_setas_diagr.tag_bind(self.seta_dir_diag, '<ButtonRelease-1>', self.SoltarSetaDirDado)

        self.canva_setas_grafs.tag_bind(self.seta_esq_graf, '<ButtonPress-1>', self.PressSetaEsqPlot)
        self.canva_setas_grafs.tag_bind(self.seta_esq_graf, '<ButtonRelease-1>', self.SoltarSetaEsqPlot)

        self.canva_setas_grafs.tag_bind(self.seta_dir_graf, '<ButtonPress-1>', self.PressSetaDirPlot)
        self.canva_setas_grafs.tag_bind(self.seta_dir_graf, '<ButtonRelease-1>', self.SoltarSetaDirPlot)

        self.janela.mainloop() 

    def SelecionarCB(self, evento): #Essa função permite que a seleção do checkbox seja feita com o mouse

            x, y = evento.x, evento.y #capturando as coordenadas do botão esquerdo do mouse ao ser pressionado

            for i, (x0, y0, x1, y1) in enumerate(self.coords_checkboxes): 

                if x0 <= x <= x1 and y0 <= y <= y1 and self.val_logico_cb[i] == False: #se as coordenadas do botão do mouse estiver sobre o checkbox e se o valor lógico dele for falso

                    self.val_logico_cb[i] = True #ele muda para verdadeiro
                    self.val_logico_cb[i-1] = False #o outro checkbox muda para falso

                    self.MarcarCB() #e a marcação no interior do checkbox aparece

    def MarcarCB(self): #Essa função cria a marcação no interior do checkbox quando ele é selecionado

        self.canva_checkbox.delete("all") #limpando o canva dos checkboxes

        for i, (valor_logico, (x0, y0, x1, y1)) in enumerate(zip(self.val_logico_cb, self.coords_checkboxes)):

            self.canva_checkbox.create_oval(x0, y0, x1, y1, outline="black", width=2, fill="white" if valor_logico else "white") #Criando o círculo dos checkboxes

            if valor_logico: #se o valor lógico de um checkbox for TRUE,

                #as coordenadas do centro do círculo são calculadas

                centro_cb_x = (x0 + x1) / 2 
                centro_cb_y = (y0 + y1) / 2
                espaçamento = 6.4

                self.canva_checkbox.create_oval(centro_cb_x - espaçamento, centro_cb_y - espaçamento, centro_cb_x + espaçamento, centro_cb_y + espaçamento, outline="black", width=0, fill="black") #e o círculo interno é criado com uma margem especificada

    def PressSetaEsqDado(self, evento):
        
        self.canva_setas_diagr.itemconfig(self.seta_esq_diag, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        self.canva_setas_diagr.move(self.seta_esq_diag, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSetaEsqDado(self, evento):

        self.canva_setas_diagr.itemconfig(self.seta_esq_diag, fill='white')  # Restaura a cor original
        self.canva_setas_diagr.move(self.seta_esq_diag, 0, -2)  # Move o triângulo de volta para cima
        self.indice_dado = (self.indice_dado - 1)%len(self.dados_plot)
        self.PassarPlot(self.indice_dado)

    def PressSetaDirDado(self, evento):
        
        self.canva_setas_diagr.itemconfig(self.seta_dir_diag, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        self.canva_setas_diagr.move(self.seta_dir_graf, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSetaDirDado(self, evento):

        self.canva_setas_diagr.itemconfig(self.seta_dir_diag, fill='white')  # Restaura a cor original
        self.canva_setas_diagr.move(self.seta_dir_diag, 0, -2)  # Move o triângulo de volta para cima
        self.indice_dado = (self.indice_dado + 1)%len(self.dados_plot)
        self.PassarPlot(self.indice_dado)

    def PressSetaEsqPlot(self, evento):
        
        self.canva_setas_grafs.itemconfig(self.seta_esq_graf, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        self.canva_setas_grafs.move(self.seta_esq_graf, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSetaEsqPlot(self, evento):

        self.canva_setas_grafs.itemconfig(self.seta_esq_graf, fill='white')  # Restaura a cor original
        self.canva_setas_grafs.move(self.seta_esq_graf, 0, -2)  # Move o triângulo de volta para cima
        self.indice_diag = (self.indice_diag - 1)%len(self.lista_str_result[0])
        self.indice_graf = (self.indice_graf - 1)%len(self.lista_str_props)
        
        if self.indice_dado==0: self.PassarDadoEnergia(self.indice_diag)
        else: self.PassarGrafico(self.indice_graf)

    def PressSetaDirPlot(self, evento):
        
        self.canva_setas_grafs.itemconfig(self.seta_dir_graf, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        self.canva_setas_grafs.move(self.seta_dir_graf, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSetaDirPlot(self, evento):

        self.canva_setas_grafs.itemconfig(self.seta_dir_graf, fill='white')  # Restaura a cor original
        self.canva_setas_grafs.move(self.seta_dir_graf, 0, -2)  # Move o triângulo de volta para cima
        self.indice_diag = (self.indice_diag + 1)%len(self.lista_str_result[0])
        self.indice_graf = (self.indice_graf + 1)%len(self.lista_str_props)
        
        if self.indice_dado==0: self.PassarDadoEnergia(self.indice_diag)
        else: self.PassarGrafico(self.indice_graf)

    def PassarPlot(self, indice):

        self.ind_dado = indice
        str_result = self.dados_plot[self.ind_dado]
        self.lbl_tit_diag.config(text = str_result)
        self.ind_dado_en = indice
        dado = self.lista_str_result[0][self.ind_dado_en]
        self.lbl_tit_plot.config(text = dado)
        
        rely_frame_cdado = self.alt_frame_input + self.marg_frames_y + self.marg_ctrle_frams
        rely_frame_cplot = rely_frame_cdado + self.alt_frame_setas + self.marg_ctrle_frams
        rely_frame_exprs = rely_frame_cplot + self.alt_frame_setas + self.marg_dados_frams
        rely_frame_plots = rely_frame_exprs + self.ind_dado*self.alt_frame_exprs + self.ind_dado*self.marg_dados_frams

        self.frame_cdado.place(relx = self.marg_frames_x, rely = rely_frame_cdado, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_setas)
        self.frame_cplot.place(relx = self.marg_frames_x, rely = rely_frame_cplot, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_setas)
        self.frame_exprs.place(relx = self.marg_frames_x, rely = rely_frame_exprs, relwidth = 1 - 2*self.marg_frames_x, relheight = self.ind_dado*self.alt_frame_exprs)
        self.frame_plots.place(relx = self.marg_frames_x, rely = rely_frame_plots, relwidth = 1 - 2*self.marg_frames_x, relheight = self.alt_frame_plots[self.ind_dado+1])

        lrel_lbl_diag = self.lbl_tit_diag.winfo_reqwidth()/self.larg_canva_bs
        self.lbl_tit_diag.place(relx = (1 - lrel_lbl_diag)/2, rely = self.rely_tit_diag)
        
        if self.ind_dado == 0: self.PassarDadoEnergia(self.indice_diag)
        else: self.PassarGrafico(0)

    def PassarDadoEnergia(self, indice):

        # try: canvas_dado_en
        # except NameError: canvas_dado_en = None

        # if canvas_dado_en is not None: canvas_dado_en.get_tk_widget().destroy()

        self.ind_dado_en = indice
        dado = self.lista_str_result[0][self.ind_dado_en]
        self.lbl_tit_plot.config(text = dado)
        self.resultado.PlotDiagrama(dado)
        self.lrel_lbl_plot = self.lbl_tit_plot.winfo_reqwidth()/self.larg_canva_bs
        self.lbl_tit_plot.place(relx = (1 - self.lrel_lbl_plot)/2, rely = self.rely_tit_graf)
        canvas_dado_en = FigureCanvasTkAgg(fig_dado_en, master=self.frame_plots)
        canvas_dado_en.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)
        canvas_dado_en.draw()

    def PassarGrafico(self, indice):

        self.ind_graf = indice
        prop = self.lista_str_props[self.ind_graf]
        self.lbl_tit_plot.config(text = prop[0])
        self.resultado.PlotEquação(prop)
        self.resultado.PlotGrafico(prop)
        self.lrel_lbl_plot = self.lbl_tit_plot.winfo_reqwidth()/self.larg_canva_bs
        self.lbl_tit_plot.place(relx = (1 - self.lrel_lbl_plot)/2, rely = self.rely_tit_graf)
        canvas_expr = FigureCanvasTkAgg(fig_eq, master=self.frame_exprs)
        canvas_expr.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)
        #canvas_expr.draw()
        canvas_graf = FigureCanvasTkAgg(fig_graf, master=self.frame_plots)
        canvas_graf.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)
        #canvas_graf.draw()

    def Input(self):

        #Dados de entrada (input)

        self.indice_dado = 0
        self.indice_graf = 0

        try:

            # spin1 = Rational(self.entr_spin1.get())
            # spin2 = Rational(self.entr_spin2.get())
            # int_zmn_abs = Rational(self.entr_int_zmn.get())
            # int_dip_abs = Rational(self.entr_int_dip.get())
            # sinal_J = int(self.val_logico_cb[0])*'+' + int(self.val_logico_cb[1])*'-'

            spin1 = Rational('1/2')
            spin2 = Rational('1/2')
            int_zmn_abs = Rational('0')
            int_dip_abs = Rational('0')
            sinal_J = self.val_logico_cb[0]*'+' + self.val_logico_cb[1]*'-'
            
            if not(4*float(spin1)%2==0 and 4*float(spin2)%2==0 and 0<float(spin1)<=1 and 0<float(spin2)<=1 and int_zmn_abs>=0 and int_dip_abs>=0): 
                raise ValueError("Os spins devem ser inteiros ou semi-inteiros positivos e menores ou iguais a 1 e as constantes de interação devem ser não negativas!")
            
            else: 
                
                self.sistema = Sistema([spin1, spin2], sinal_J, [int_zmn_abs, int_dip_abs])
                self.lista_str_props = self.sistema.lista_propriedades
                self.resultado = Resultados(self.sistema)
                self.lista_str_result = self.resultado.lista_resultados
                self.PassarPlot(self.indice_dado)
        
        except ValueError as ve: messagebox.showerror("Erro", f"Valor(es) incorreto(s).\nDetalhes do erro: {ve}")

interface = Interface('USUARIO').Widgets()