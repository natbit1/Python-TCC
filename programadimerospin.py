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

        self.simbols = {
            
            r'S_{A}': r'\mu_{0}', #Momento do magnético do spin
            r'S_{B}': 'N', #Número de dímeros
            r'S_{C}': 'g', #Constante giromagnética 
            r'S_{D}': r'\mu_{B}', #Momento do campo magnético
            r'S_{E}': r'k_{B}', #Constante de Boltzmann
            r'S_{F}': 'J', #Constante de troca
            r'S_{H}': 'T', #Temperatura
            r'S_{I}': r'\beta', #Fator β = 1/(k_{B}*T)
                        
        }

    def CriarSimb(self, simb): #ESSA FUNÇÃO CRIA UM NOVO SÍMBOLO A PARTIR DE UM NOME E PROPRIEDADES

        ind_simb, props_simb = simb #Separando o nome do símbolo e suas propriedades

        symbol_args = { #Criando dicionário com as propriedades do símbolo

            'real': props_simb[0], #Propriedade real
            'constant': props_simb[1], #Propriedade constante
            **({'positive': True} if props_simb[2] else {'negative': True}), #Propriedade sinal
            'commutative': props_simb[3] #Propriedade comutativa
        }

        return Symbol(list(self.simbols.keys())[ind_simb], **symbol_args)
    
    def ExtrairMult(self, expr): #ESSA FUNÇÃO EXTRAI O NÚMERO QUE MULTIPLICA A EXPRESSÃO

        if expr.args: return float(expr.args[0]) #Se a expressão tiver argumentos, o primeiro argumento é o número que multiplica a expressão
        else: return 1 #Se não houver argumentos, o número que multiplica a expressão é 1

    def FormatExpr(self, arg):

        if not isinstance(arg, Basic) or not arg.args: return arg
        else:

            novos_args = [self.FormatExpr(arg_int) for arg_int in arg.args]
            nova_expr = self.Alteracoes(arg.func(*novos_args))

            return nova_expr

    def Alteracoes(self, arg):

        if arg.is_Add:

            if arg.find(lambda arg_int: arg_int.is_Pow and arg_int.base.is_Add and arg_int.exp.is_negative):

                arg_novo = 0

                for arg_soma in arg.args:

                    if isinstance(arg_soma, Mul) and isinstance(arg_soma.args[-1], Add): arg_soma_novo = Add(*[arg_int_soma*Mul(*arg_soma.args[:-1]) for arg_int_soma in arg_soma.args[-1].args])
                    else: arg_soma_novo = arg_soma

                    arg_novo = arg_novo + arg_soma_novo

                return self.SomarFracao(arg_novo)

            else: return self.FatorarSoma(arg)

        elif arg.is_Mul:

            if any(arg_mul.is_Pow and arg_mul.base.is_Add and arg_mul.exp.is_negative for arg_mul in arg.args): 
            
                if arg.has(log): return arg
                else: return self.AgruparPotencias(arg)

            else:

                if arg.args[-1].is_Add:

                    arg_novo = Add(*[arg_soma*Mul(*arg.args[:-1]) for arg_soma in arg.args[-1].args])
                
                    return self.FatorarSoma(arg_novo)
            
                else: return arg

        else: return arg

    def AgruparPotencias(self, arg):

        if arg.is_Mul and any(arg_mul.is_Pow and arg_mul.base.is_Add and arg_mul.exp.is_negative for arg_mul in arg.args):
    
            arg = Mul(*arg.args)

            args_int_arg = self.SepararArgs(arg)
            const_arg, args_pow = args_int_arg.constnum, args_int_arg.pow
            args_pow_arg = {}

            for arg_pow in [(const_arg, 1)] + list(args_pow.items()):

                if isinstance(arg_pow[0], Symbol):

                    if not arg_pow[0].assumptions0.get('constant') and arg.args[-1].is_Pow and arg.args[-1].base.is_Add and arg.args[-1].exp.is_negative: pass
                    else:

                        if abs(arg_pow[1]) in list(args_pow_arg.keys()): args_pow_arg[arg_pow[1]] = args_pow_arg[arg_pow[1]]*arg_pow[0]**int(arg_pow[1]/abs(arg_pow[1])) 
                        else: args_pow_arg.update({arg_pow[1]: arg_pow[0]})

                else: 
                    
                    if isinstance(arg_pow[0], Number) and arg_pow[0]!=1: 

                        args_pow_arg.update({1: arg_pow[0]})

                    else: pass

            args_pow = [Pow(args_pow_arg[expo], expo, evaluate=expo==1) for expo in list(args_pow_arg.keys())]

            return Mul(*(args_pow + [arg/Mul(*args_pow)]), evaluate=False)
        
        else: return arg

    def FatorarSoma(self, arg): #ESSA FUNÇÃO EXTRAI O FATOR COMUM DE UMA SOMA DE EXPONENCIAIS
            
        if isinstance(arg, Add):
        
            if not arg.has(log) and not arg.find(lambda arg_int: arg_int.is_Pow and arg_int.base.is_Add and arg_int.exp.is_negative):

                lista_exps = [self.SepararArgs(arg).pow[E] if arg.has(exp) else 0 for arg in arg.args]

                expr_fat = factor_terms(arg) #Fatorando a expressão

                if all(isinstance(Exp, Basic) and not Exp.find(lambda arg_exp: arg_exp.is_Rational and not arg_exp.is_Integer) for Exp in lista_exps): 

                    soma_exp = expand(Mul(*[arg for arg in expr_fat.args if arg.has(exp)])) #Separando os argumentos que são potências de e
                    coef_lin_comum = simplify(expr_fat/soma_exp)

                else:

                    coef_lin_comum = expr_fat/expr_fat.args[-1] if expr_fat.is_Mul else 1 #Encontrando o fator comum da expressão
                    soma_exp = expr_fat/coef_lin_comum #Separando o coeficiente linear comum da soma das exponenciais

                max_exp = max(lista_exps) #Maior expoente da soma

                fator_exp = 1 if max_exp<=0 else exp(max_exp)
                lista_razao_exp = [arg_soma/fator_exp for arg_soma in soma_exp.args] if soma_exp.is_Add else [soma_exp]
                fator_comum = coef_lin_comum*fator_exp

                return Mul(fator_comum, Add(*lista_razao_exp), evaluate=fator_comum==1) #Retornando a expressão na forma de soma de potências com o fator comum
        
            else:

                fator_comum = gcd(arg.args)
                soma_args = 0

                for arg_soma in arg.args:

                    if arg_soma.has(log): arg_soma_novo = factor_terms(arg_soma)
                    else: arg_soma_novo = arg_soma

                    soma_args = soma_args + self.AgruparPotencias(arg_soma_novo/fator_comum)

                fator_const = self.FatorComum(soma_args.args)
                expo = list(soma_args.find(exp))[0].exp
                prod_arg_simb = expo/self.SepararArgs(expo).constnum
                fator_KB = 1

                for arg_soma in soma_args.args:

                    args_pot = self.SepararArgs(arg_soma).pow
                    bases = list(args_pot.keys())
                    ind_J = 0 if prod_arg_simb.is_positive else 1

                    if prod_arg_simb.args[ind_J] in bases and prod_arg_simb.args[ind_J-1] not in bases:

                        pot_KB = prod_arg_simb.args[ind_J]**args_pot[prod_arg_simb.args[ind_J]]
                        fator_KB = pot_KB

                        break

                return fator_comum*fator_const*fator_KB*Add(*[arg/(fator_const*fator_KB) for arg in soma_args.args])

        else: return arg

    def SomarFracao(self, arg):

        partes_args = {}

        for arg_add in arg.args:

            num_arg, den_arg = self.PartesFracao(arg_add)

            if den_arg in list(partes_args.keys()): partes_args[den_arg] = partes_args[den_arg] + num_arg
            else: partes_args.update({den_arg: num_arg})

        num_soma_frac, den_soma_frac = 0, 1

        for den_frac, num_frac in list(partes_args.items()):

            den_soma_frac = self.FatorarSoma(den_soma_frac)
            fator_comum = self.FatorComum([den_soma_frac, den_frac])

            num_soma_frac = num_soma_frac*den_frac/fator_comum + den_soma_frac*num_frac/fator_comum
            den_soma_frac = den_soma_frac*den_frac/fator_comum

        num_soma_frac = expand(num_soma_frac)

        if num_soma_frac.is_Add:

            arg_log, arg_exp = 0, 0

            for arg_soma in num_soma_frac.args:

                if arg_soma.has(log): arg_log = arg_log + arg_soma
                else: arg_exp = arg_exp + arg_soma

            soma_frac = self.FatorarSoma(self.FatorarFracao(arg_log/den_soma_frac) + self.FatorarFracao(arg_exp/den_soma_frac))

        else: soma_frac = self.FatorarFracao(num_soma_frac/den_soma_frac)

        return soma_frac
    
    def SepararArgs(self, expr):

        arg_const_num = 1
        args_pow_expr = {}
        args_const = []
        args_var = []

        expr_mul = expr if isinstance(expr, Mul) else Mul(expr, 1, evaluate=False)

        for arg in expr_mul.args:

            if isinstance(arg, Basic) and arg.args:

                if isinstance(arg, Mul) and not arg.has(exp):

                    arg_const_num = arg.args[0]
                    args_pow_expr.update({arg_mul: 1 for arg_mul in arg.args[1:]})

                elif isinstance(arg, Pow): 
                    
                    args_pow_expr.update({arg_pow: arg.exp for arg_pow in arg.base.args}
                                        if arg.base.is_Mul else
                                        {arg.base: arg.exp})
                                        
                elif arg.func==exp: args_pow_expr.update({E: arg.exp})
                else: args_pow_expr.update({arg: 1})

            else:

                if isinstance(arg, Symbol): args_pow_expr.update({arg: 1})
                elif arg!=1: arg_const_num = arg
                else: pass

        for arg in expr_mul.args:

            if arg.is_Mul and not arg.has(exp):

                for arg_mul in arg.args:

                    if arg_mul.is_Symbol and not arg_mul.assumptions0.get('constant'): args_var.append(arg_mul)
                    else: args_const.append(arg_mul)

            else:
                        
                if arg.find(lambda arg_int: arg_int.is_Symbol and not arg_int.assumptions0.get('constant')): args_var.append(arg)
                else: 
                    
                    if arg!=1: args_const.append(arg)
                    else: pass
        
        arg_var = Mul(*args_var, evaluate = False)
        arg_const = Mul(*args_const, evaluate = False)

        args = namedtuple("args", ["constnum", "pow", "const", "var"])

        return args(constnum = arg_const_num, pow = args_pow_expr, const = arg_const, var = arg_var)
    
    def FatorComum(self, lista_exprs):

        arg_const, args_pow = self.SepararArgs(lista_exprs[0]).constnum, self.SepararArgs(lista_exprs[0]).pow
        bases = set(args_pow.keys())
        args_pow = []

        for expr in lista_exprs:

            arg_expr_const = self.SepararArgs(expr).constnum

            if arg_const==arg_expr_const or (arg_const.is_integer and arg_expr_const.is_integer): 
                
                if arg_const<0 and arg_expr_const<0: arg_const = -gcd(arg_const, arg_expr_const)
                else: arg_const = gcd(arg_const, arg_expr_const)
            
            else: 
                
                if arg_const<0 and arg_expr_const<0: arg_const = -1
                else: arg_const = 1

            arg_pow = self.SepararArgs(expr).pow
            args_pow.append(arg_pow)
            bases = bases & set(arg_pow.keys())
            
        args_pow = Mul(*[base**min([arg_pow[base] for arg_pow in args_pow]) for base in bases])

        return Mul(arg_const, args_pow, evaluate=abs(arg_const)==1)
    
    def FatorarFracao(self, arg):
        
        if isinstance(arg, Mul) and arg.args[-2].is_Pow and arg.args[-2].base.is_Add and arg.args[-2].exp.is_negative and not arg.args[-1].find(lambda arg_int: arg_int.is_Pow and arg_int.base.is_Add and arg_int.exp.is_negative):

            frac = self.PartesFracao(arg)

            return self.AgruparPotencias(self.FatorarSoma(frac[0])/self.FatorarSoma(frac[1]))
        
        else: return arg

    def PartesFracao(self, arg):

        if arg.is_Mul:

            lista_num, lista_den = [], []

            arg = Mul(*arg.args)

            for arg_mul in arg.args:

                if arg_mul.is_Number: num_arg_mul, den_arg_mul = fraction(arg_mul)
                else:

                    if arg_mul.is_Pow and arg_mul.exp.is_negative: num_arg_mul, den_arg_mul = 1, arg_mul.base**(-arg_mul.exp)
                    else: num_arg_mul, den_arg_mul = arg_mul, 1

                if num_arg_mul!=1: lista_num.append(num_arg_mul)
                else: pass

                if den_arg_mul!=1: lista_den.append(den_arg_mul)
                else: pass

            return (Mul(*lista_num, evaluate=False), Mul(*lista_den, evaluate=False))

        else: return (arg, 1)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    

class Sistema:

    def __init__(self, conj_spins, bool_sinal_J, int_inter_abs):

        self.spins = conj_spins
        self.bool_sinal_J = bool_sinal_J
        self.int_inter_abs = int_inter_abs
        self.expr = Expressões()

    def Hamiltoniano(self): #ESSA FUNÇÃO CALCULA O HAMILTONIANO DO SISTEMA NA BASE ACOPLADA

        #Criando símbolo para a constante de troca

        J = self.expr.CriarSimb([5, (True, True, self.bool_sinal_J, True)]) #Constante de troca com real = True, constant = True, sinal = True, comutative = True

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
  
        return {

            'H': H_hei,
            **({'Z': H_zmn} if self.int_inter_abs[0] else {}),
            **({'D': H_dip} if self.int_inter_abs[1] else {})
        }

    def Propriedades(self): #ESSE MÉTODO CALCULA AS PROPRIEDADES MAGNÉTICAS E TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO

        #Criando símbolos

        const_bool = (True, True, True, True) #real = True, constant = True, sinal = True, comutative = True
        var_bool = (True, False, True, True) #real = True, constant = False, sinal = True, comutative = True

        N = self.expr.CriarSimb([1, const_bool]) #Número de dímeros
        g = self.expr.CriarSimb([2, const_bool]) #Constante giromagnética
        kB = self.expr.CriarSimb([4, const_bool]) #Constante de Boltzmann
        μB = self.expr.CriarSimb([3, const_bool]) #Magneton de Bohr
        T = self.expr.CriarSimb([6, var_bool]) #Temperatura
        β = self.expr.CriarSimb([7, var_bool]) #Fator β = 1/(kB*T)

        #Função de partição canônica

        H_inters = list(self.Hamiltoniano().values()) #Hamiltonianos das interações
        H = sum(H_inters, zeros(*H_inters[0].shape)) #Hamiltoniano total
        exp_H = exp(-β*H) #Matriz exponencial do Hamiltoniano
        Z = (exp_H.trace()) #Função de partição canônica para um sistema de N dímeros desacoplados

        #Média e variância dos momentos magnéticos

        ρ = exp_H/Z #Matriz densidade
        µz = -g*μB*self.Sz #Representação matricial do momento magnético dos spins na direção z

        #Propriedades termodinâmicas e magnéticas

        U = N*(H*ρ).trace()
        S = -N*kB*(ρ*ρ.log()).trace()
        F = U - S/(kB*β)
        c = -β*diff(S, β) #Calor específico
        M = (µz*ρ).trace() #Média dos momentos magnéticos
        χ = β*((µz**2*ρ).trace() - M**2)

        return {'Energia interna': ('U', U), 
                'Entropia': ('S', S), 
                'Energia livre de Helmholtz': ('F', F), 
                'Calor especifico': ('c', c), 
                'Magnetização': ('m', M), 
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
        self.expr = Expressões()
        self.base_acoplada = Descrição(self.sistema.spins).BaseAcoplada()
        self.dados_plot = [

            [['Distribuição de energia', 'Propriedades termodinâmicas']], 
            [['Hamiltoniano', 'Diagrama de energias'], list(self.sistema.Propriedades().keys())],
            [[' | '.join(self.CombInters(i).nvlkey.keys()) for i in range(2)]] if len(self.H_inters)==3 else [] 
        ]

        #PARÂMETROS DE AJUSTE DO DIAGRAMA

        #Figura

        self.cor_figuras = '#010a1c' #cor de fundo da figura
        self.mar_hori_diag = 0.00 #margem horizontal da janela do diagrama
        self.mar_base_diag = 0.05 #margem da base da janela do diagrama
        self.mar_topo_diag = 0.05 #margem da altura da janela do diagrama

        #Eixo x

        self.min_x, self.max_x = 0, 10 #Limites de plotagem para o eixo x
        self.dif_x = self.max_x - self.min_x #Diferença entre os limites do eixo 

        #Linhas de nível

        self.lar_colunas = 0.15*self.dif_x #Largura das colunas
        self.esp_colunas = 0.15*self.dif_x #Espaçamento entre as colunas
        self.lar_lin_nivel = 8.0*self.lar_colunas/self.base_acoplada.dim #largura das linhas de energia em pontos
        self.cor_lin_nvl = ['#bff4ff', #Cor das linhas de nível Heisenberg
                            '#ffbfbf', #Cor das linhas de nível Heisenberg + Zeeman
                            '#bfffc2'] #Cor das linhas de nível Heisenberg + Dipolar + Zeeman

        #Linhas tracejadas

        self.lar_lin_trac = 0.5*self.esp_colunas #largura das linhas tracejadas
        self.cor_lin_trac = '#858585' #cor da linha tracejada
        self.tam_traço = 8.0*self.lar_lin_trac #Comprimento dos traços das linhas tracejadas 
        self.esp_traço = 6.0*self.lar_lin_trac #Espaçamento dos traços das linhas tracejadas

        #Setas verticais

        self.lar_setas_vert = 0.07*self.lar_colunas #largura das linhas verticais
        self.cor_seta = '#858585' #cor das setas verticais
        self.mar_seta = 0.03 #margem relativa da setas verticais sobre a diferença entre os níveis de energia
        self.alt_ponta_seta = 0.04 #Altura da ponta das setas

        #Textos
        
        self.font_txt = 'verdana' #Fonte do texto
        self.tam_txt_nvl = 30*self.lar_colunas//self.base_acoplada.dim #Tamanho da fonte das labels de energia
        self.tra_fd_nvl = 0.7 #transparência do fundo de texto do nível de energia
        self.cor_fd_nvl = '#010212' #cor do fundo de texto dos níveis
        self.mar_txt_nvl = 0.06*self.lar_colunas #margem horizontal das labels de energia em relação às linhas de nível
        self.mar_txt_dif = 0.03*self.lar_colunas #Margem das diferenças de energia em relação às setas
        self.tra_fd_dif = 0.00 #transparência do fundo da diferença de energia
        self.cor_fd_dif = '#010a1c' #cor do fundo de texto da diferença dos níveis
        self.tam_txt_dif = 35*self.lar_colunas//self.base_acoplada.dim #magem do texto das diferenças de energia em relação à linha vertical
        self.tam_txt_ket = 30*self.lar_colunas//self.base_acoplada.dim  #Tamanho da fonte das labels dos estados
        self.cor_bd_fd_ket = 'none' #cor da borda de fundo do texto
        self.tra_fd_ket = 0.0 #transparência do fundo dos estados
        self.mar_txt_ket = 0.015 #margem horizontal dos kets em relação às linhas de nível
        self.cor_txt_ket = 'white' #cor do texto dos diagramas
        self.tam_fd_txt = 0.5 #tamanho do fundo do texto
        self.cor_txt_nvl = ['#bff4ff', #Cor da fonte das energias Heisenberg
                            '#ffbfbf', #Cor da fonte das energias Heisenberg + Zeeman ou #Heisenberg + Dipolar
                            '#bfffc2'] #Cor da fonte das energias Heisenberg + Dipolar + Zeeman

        self.tam_leg_cols = 15 #Tamanho das legendas das colunas 
        self.cor_leg_col = 'black' #Cor da legenda das colunas
        
        self.rely_leg_cols = 0.05 #Posição relativa y das legendas

        self.cor_fd_txt = '#707070' #cor do fundo do texto
        self.cor_fd_leg_col = 'white' #cor do fundo da legenda das colunas
        self.tra_fd_leg_col = 1.00 #transparência do fundo da legenda das colunas

        self.mar_hori_H = 0.3 #margem horizontal janela Hamiltoniano
        self.mar_base_H = 0.2 #margem da base da janela Hamiltoniano
        self.mar_topo_H = 0.05 #margem do topo da janela Hamiltoniano

        self.tam_texto_H = 90//self.base_acoplada.dim #Tamanho da fonte do Hamiltoniano
        self.cor_texto_H = 'white' #Cor da fonte do Hamiltoniano

        self.cor_fd_H = '#010212' #Cor do fundo do Hamiltoniano
        self.cor_bd_fd_H = 'none' #Cor da borda de fundo do Hamiltoniano
        self.transp_fd_H = 0.7 #Transparência do fundo do Hamiltoniano

        self.mar_hori_expr = 0.3 #margem horizontal da janela das expressões matemáticas
        self.mar_base_expr = 0.2 #margem da base da janela das expressões matemáticas
        self.mar_topo_expr = 0.05 #margem do topo da janela das expressões matemáticas
        
        self.tam_texto_expr = 15 #Tamanho do texto das expressões
        
        self.cor_texto_expr = 'white' #Cor do texto das expressões

        self.cor_fd_expr = self.cor_fd_H
        self.cor_bd_fd_expr = self.cor_bd_fd_H
        self.transp_fd_expr = self.transp_fd_H

        self.mar_hori_graf = 0.3
        self.mar_base_graf = 0.2
        self.mar_topo_graf = 0.05
        self.cor_curva_graf = '#f5ecab'
        self.cor_fundo_graf = '#707070'
        self.transp_fd_graf = 0.05

    def CombInters(self, ind): #ESSA FUNÇÃO RETORNA UMA LISTA CONTENDO OS NÍVEIS DE ENERGIA CORRESPONDENTES A CADA CONJUNTO DE INTERAÇÕES. CADA NÍVEL DE ENERGIA É A CHAVE (KEY) DE UM DICIONÁRIO ASSOCIADA AOS RESPECTIVOS ESTADOS (VALUE)
        
        comb_inters_nvl_key, comb_inters_est_key = {}, {}
        inters = list(self.H_inters.items())
        combs_inters_ZD = [tuple([dict(comb) for comb in combinations(inters[1:], r)]) for r in range(0, len(inters[1:]) + 1)]

        for i, comb_ZD in enumerate(combs_inters_ZD):
            
            j = ind if i==1 else 0

            comb_inters = sorted(sum([inters[0][1]] + list(comb_ZD[j].values()), zeros(self.base_acoplada.dim)).diagonal())
            autval_autest = {}
            
            for ind_en, en in enumerate(comb_inters):

                if en in autval_autest: autval_autest[en].append(self.base_acoplada.estados[ind_en])
                else: autval_autest.update({en: [self.base_acoplada.estados[ind_en]]})

            autest_autval = {self.base_acoplada.estados[i]: comb_inters[i] for i in range(len(self.base_acoplada.estados))}
            key = ' + '.join([inters[0][0]] + list(comb_ZD[j].keys()))

            comb_inters_nvl_key.update({key: autval_autest})
            comb_inters_est_key.update({key: autest_autval})

            comb_inters = namedtuple("comb_inters", ["nvlkey", "estkey"])

        return comb_inters(nvlkey = comb_inters_nvl_key, estkey = comb_inters_est_key)

    def LinhasNiveis(self, niveis_inters, eixos_energia):

        for ind_col, leg_col in enumerate(niveis_inters.keys()):

            x_inicial = (self.min_x + self.max_x + (2*ind_col - len(niveis_inters))*(self.lar_colunas + self.esp_colunas) + self.esp_colunas)/2
            x_final = x_inicial + self.lar_colunas
            x_med = (x_inicial + x_final)/2
            
            for ind_nvl, nvl in enumerate(niveis_inters[leg_col].keys()):

                nivel_coords_x = [x_inicial, x_final]
                nivel_coords_y = [self.expr.ExtrairMult(nvl), self.expr.ExtrairMult(nvl)]
                str_tex_nvl = self.ExpressãoTeX([f"E_{ind_nvl + 1}", nvl])
                str_tex_ket = self.ExpressãoTeX(['', niveis_inters[leg_col][nvl]])

                eixos_energia.plot(nivel_coords_x, nivel_coords_y, marker = None, color = self.cor_lin_nvl[ind_col], linewidth = self.lar_lin_nivel)
                eixos_energia.text(x_inicial - self.mar_txt_nvl, self.expr.ExtrairMult(nvl), str_tex_nvl, fontsize=self.tam_txt_nvl, fontweight='bold', 
                                        color = self.cor_txt_nvl[ind_col], ha='right', va='center', bbox=dict(facecolor=self.cor_fd_nvl, 
                                        edgecolor=self.cor_bd_fd_ket, boxstyle=f'round,pad={self.tam_fd_txt}', alpha=self.tra_fd_nvl))
                eixos_energia.text(x_med, self.expr.ExtrairMult(nvl) + self.mar_txt_ket*(self.max_energia - self.min_energia), str_tex_ket, fontsize=self.tam_txt_ket, fontweight='bold', 
                                        color = self.cor_txt_ket, ha='center', va='bottom', bbox=dict(facecolor=self.cor_fd_txt, edgecolor=self.cor_bd_fd_ket, 
                                        boxstyle=f'round,pad={self.tam_fd_txt}', alpha=self.tra_fd_ket))

            eixos_energia.text(x_med/self.dif_x, self.rely_leg_cols, leg_col, fontdict = dict(fontsize = self.tam_leg_cols, fontweight='bold', color = self.cor_leg_col, family=self.font_txt), 
                                    ha='center', va='center', bbox=dict(facecolor=self.cor_fd_leg_col, edgecolor=self.cor_bd_fd_ket, boxstyle='round,pad='+str(self.tam_fd_txt), alpha=self.tra_fd_leg_col), 
                                    transform=eixos_energia.figure.transFigure)

    def LinhasTracejadas(self, niveis_inters, eixos_energia):

        for ind_col, col in enumerate(list(niveis_inters.values())[:-1]):

            for est in col.keys():

                x_final_lin = (self.min_x + self.max_x + (2*(ind_col + 1) - len(niveis_inters))*(self.lar_colunas + self.esp_colunas) - self.esp_colunas)/2 #Coordenada x final das linhas inicializada

                for i in range(2):

                    x_inicial_lin, x_final_lin = x_final_lin, x_final_lin + self.esp_colunas/2

                    coords_x_linha = [x_inicial_lin, x_final_lin]
                    coords_y_linha = [self.expr.ExtrairMult(list(niveis_inters.values())[j][est]) for j in (ind_col + i, ind_col + 1)]

                    linha, = eixos_energia.plot(coords_x_linha, coords_y_linha, color = self.cor_lin_trac, linestyle='--', linewidth = self.lar_lin_trac)
                    linha.set_dashes([self.tam_traço, self.esp_traço, 0, 0])
                
    def SetasVerticais(self, niveis_inters, eixos_energia):

        for ind_col, col in enumerate(niveis_inters.values()):

            x_lin = (self.min_x + self.max_x + (2*(ind_col + 1) - len(niveis_inters))*(self.lar_colunas + self.esp_colunas) - self.esp_colunas)/2

            for ind_nvl in range(len(col.keys())-1):

                med_niv_energ = self.expr.ExtrairMult(sum(list(col.keys())[ind_nvl:ind_nvl+2])/2)
                dif_niv_energ = list(col.keys())[ind_nvl+1] - list(col.keys())[ind_nvl]
                    
                eixos_energia.text(x_lin + self.mar_txt_dif, med_niv_energ, self.ExpressãoTeX(['', dif_niv_energ]), fontdict = dict(fontsize = self.tam_txt_dif, 
                                fontweight='bold', color = self.cor_txt_ket, family=self.font_txt), ha='left', va='center', bbox=dict(facecolor=self.cor_fd_dif, 
                                edgecolor=self.cor_bd_fd_ket, boxstyle=f'round,pad={self.tam_fd_txt}', alpha=self.tra_fd_dif))
                
                for i in range(2):

                    eixos_energia.arrow(x_lin, med_niv_energ, 0, (2*i-1)*self.expr.ExtrairMult((1/2 - self.mar_seta)*dif_niv_energ), length_includes_head=True, 
                                        head_width=(2/(3**1/2))*self.alt_ponta_seta, head_length=self.alt_ponta_seta, linewidth=self.lar_setas_vert, color=self.cor_seta)

    def OrdenarTex(self, func):

        somas = list(func.find(Add))
        prods = list(func.find(Mul))      
        
        args_soma_log, args_somas_pot = {}, {}
        latex_somas, latex_prods = {}, {}

        for soma in somas:

            if soma.has(log): args_soma_log.update({soma: list(soma.args)[::-1]})
            else: args_somas_pot.update({soma: sorted(soma.args, key = lambda arg_soma: self.expr.SepararArgs(arg_soma).pow[E] if arg_soma.has(exp) else 0, reverse = not self.sistema.bool_sinal_J)})

        for args_somas in [args_soma_log, args_somas_pot]:

            if any(self.expr.SepararArgs(args_soma_ord[-1]).constnum<0 for args_soma_ord in list(args_somas.values())):

                latex_somas.update({sp.latex(soma): ' '.join([('+' if i>0 and self.expr.SepararArgs(arg_soma_ord).constnum>0 else '') + sp.latex(arg_soma_ord) 
                            for i, arg_soma_ord in enumerate(args_somas[soma])]) for soma in list(args_somas.keys())})

            else: latex_somas.update({sp.latex(soma_pot): sp.latex(soma_pot) for soma_pot in list(args_somas.keys())})

        for prod in prods:

            if any(arg_prod.is_Pow and not arg_prod.base.has(log and exp) and arg_prod.exp>0 for arg_prod in prod.args): 
                
                latex_prods.update({sp.latex(prod): sp.latex(self.expr.SepararArgs(prod).const) + ' ' + sp.latex(self.expr.SepararArgs(prod).var)})

            else: latex_prods.update({sp.latex(prod): sp.latex(prod)})

        argtex = namedtuple("args", ["addtex", "multex"])

        return argtex(addtex = latex_somas, multex = latex_prods)
    
    def Separadores(self, expr_latex):

        parenteses = [(ind, car) for ind, car in enumerate(expr_latex) if car==')' or car=='(']
        lista_seps = [('(', '[', '{'), (')', ']', '}')]
        i, sep = 0, 0

        while parenteses!=[]:

            if parenteses[i][1]=='(' and parenteses[i+1][1]==')' and i<len(parenteses)-1: 
                
                ind_abre = parenteses.pop(i)[0]
                ind_fecha = parenteses.pop(i)[0]
                expr_latex = expr_latex[:ind_abre] + lista_seps[0][sep] + expr_latex[ind_abre+1:ind_fecha] + lista_seps[1][sep] + expr_latex[ind_fecha+1:]

                if i>len(parenteses)-1: i=len(parenteses)-1

            else: 
                
                if i<len(parenteses)-2: i+=1
                else:

                    if sep<2: sep+=1
                    else: sep=2

                    i = 0

        return expr_latex

    def ExpressãoTeX(self, expr): #ESSE MÉTODO GERA A EXPRESSÃO LATEX CORRESPONDENTE DO ELEMENTO A SER PLOTADO NA INTERFACE

        rcParams['text.usetex'] = True

        simb_func, func = expr[0], self.expr.FormatExpr(expr[1])
        str_latex_expr = sp.latex(func)

        match func:

            case Matrix():

                addictions = {
                    
                    0: f'${simb_func}=', 
                    'len': '$'
                }
                replacements = {

                    r'\begin{matrix}': f'\\begin{{matrix}}{{{self.base_acoplada.dim*"c"}}}',
                    'matrix': 'array',
                    **{simb.name: self.expr.simbols[simb.name] for elem in func for simb in elem.free_symbols}
                }

            case list():

                addictions = {
                    
                    0: f"\\begin{{eqnarray*}}",
                    'len': r"\end{eqnarray*}"
                }
                replacements = {

                    r'\left[': '',
                    r'\right]': ''
                }

            case _:

                addictions = {
                    
                    0: f"\\begin{{eqnarray*}}{simb_func + ' = ' if simb_func else ''}",
                    'len': r"\end{eqnarray*}"
                }
                replacements = {

                    **self.OrdenarTex(func).addtex,
                    **self.OrdenarTex(func).multex,
                    'log': 'ln',
                    r'\cdot': '',
                    **{simb.name: self.expr.simbols[simb.name] for simb in func.free_symbols}
                }

        for ind, string in addictions.items():

            if type(ind)==int:
                
                if ind: str_latex_expr = str_latex_expr[:ind] + string + str_latex_expr[ind+1:]
                else: str_latex_expr = string + str_latex_expr

            else: str_latex_expr = str_latex_expr + string

        for string1, string2 in replacements.items(): str_latex_expr = str_latex_expr.replace(string1, string2)

        return self.Separadores(str_latex_expr)

    def PlotEnergia(self, inds, frame_master): #Essa função plota o diagrama de energias do sistema

        fig_dado_en = plt.figure(figsize=(8, 2), dpi=100)
        fig_dado_en.set_facecolor(self.cor_figuras)

        eixos_energia = fig_dado_en.add_subplot(111)
        eixos_energia.axis('off') #Desativando eixos

        canvas_dado_en = FigureCanvasTkAgg(fig_dado_en, master=frame_master)
        canvas_dado_en.get_tk_widget().place(relx=0, rely=0, relwidth=1, relheight=1)

        if inds==[0,0]:

            expr_tex_H = self.ExpressãoTeX(['H', sum(self.H_inters.values(), zeros(self.base_acoplada.dim))])
            eixos_energia.text(0.5, 0.5, expr_tex_H, fontsize=self.tam_texto_H, fontweight='bold', color = self.cor_texto_H, ha='center', 
                                    va='center', bbox=dict(facecolor=self.cor_fd_H, edgecolor=self.cor_bd_fd_H, boxstyle='round,pad=0.5', 
                                    alpha=self.transp_fd_H), transform=fig_dado_en.transFigure)

        else:
            
            fig_dado_en.subplots_adjust(left=self.mar_hori_diag, right=1-self.mar_hori_diag, top=1-self.mar_topo_diag, bottom=self.mar_base_diag)

            list_CombInters = list(chain(*[inters.keys() for inters in list(self.CombInters(inds[1]).nvlkey.values())]))

            self.min_energia = self.expr.ExtrairMult(min(list_CombInters)) #Mínimo de energia
            self.max_energia = self.expr.ExtrairMult(max(list_CombInters)) #Máximo de energia
            
            lar_lin_nvl = float((self.lar_lin_nivel*(self.max_energia - self.min_energia))/(72*eixos_energia.get_window_extent().transformed(fig_dado_en.dpi_scale_trans.inverted()).height)) #Largura das linhas de nível em unidades de energia
            
            eixos_energia.set_xlim(self.min_x, self.max_x) #Configurando limites para o eixo x
            eixos_energia.set_ylim(self.min_energia - lar_lin_nvl, self.max_energia + lar_lin_nvl) #Configurando limites para o eixo y
            eixos_energia.set_position([0, 0, 1, 1])
            
            self.LinhasNiveis(self.CombInters(inds[1]).nvlkey, eixos_energia)
            self.LinhasTracejadas(self.CombInters(inds[1]).estkey, eixos_energia)
            self.SetasVerticais(self.CombInters(inds[1]).nvlkey, eixos_energia)
            
            fig_dado_en.tight_layout()

    def PlotFuncao(self, ind, frame_master):

        expr_tex = self.ExpressãoTeX(list(self.sistema.Propriedades().values())[ind])

        fig_eq = Figure(figsize=(6,6), dpi=100)
        fig_eq.set_facecolor(self.cor_figuras)

        eixos_eq = fig_eq.add_subplot(111)
        eixos_eq.axis('off') #Desativando eixos
        eixos_eq.text(0.5, 0.5, expr_tex, fontsize=self.tam_texto_expr, fontweight='bold', color = self.cor_texto_expr, ha='center', va='center', bbox=dict(facecolor=self.cor_fd_expr, 
                       edgecolor=self.cor_bd_fd_expr, boxstyle='round,pad=0.5', alpha=self.transp_fd_expr), transform=fig_eq.transFigure)
        canvas_expr = FigureCanvasTkAgg(fig_eq, master=frame_master)
        canvas_expr.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)

    #def PlotGrafico(self, ind, frame_master): #Essa função plota os gráficos das quantidades magnéticas e termodinâmicas do sistema

        #expres = Expressões(self.sistema.sinal_J)
        
        #const_mul = [n*J, n*k, n*J, k/J, n*g*μB, n*(g*μB)**2/k*t]

        #expr_graf = self.sistema.Propriedades(func[0], 'expandida', 'T')[0]

        #expr_graf = expr_graf.subs(t, J*x/k)
        #expr_graf = expr_graf/const_mul[self.sistema.lista_propriedades.index(func)]

        # fig_graf = Figure(figsize=(6, 6), dpi=100)
        # fig_graf.subplots_adjust(left=self.mar_hori_graf, right=1-self.mar_hori_graf, top=1-self.mar_topo_graf, bottom=self.mar_base_graf)
        # fig_graf.set_facecolor(self.cor_figuras)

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

        # canvas_graf = FigureCanvasTkAgg(fig_graf, master=frame_master)
        # canvas_graf.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)

class Interface:

    def __init__(self, interface):

        self.interface = interface
        self.janela = Tk()
        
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
        
        self.relx_frames = 0.01 #margem horizontal do frames
        self.rely_frames = 0.01 #margem dos frames de input e de plot em relação à borda superior e inferior da janela
        self.rely_frame_plot_input = 0.005 #margem entre os frames de dados
        self.rely_frame_selects = 0.001 #margem entre os frames de seleção
        self.relh_frame_input = 0.060 #Altura do frame dos inputs
        self.relh_frame_setas = 0.040 #Altura do frame do controle dos gráficos
        self.relh_frame_exprs = 0.160 #Altura do frame das expressões

        self.larg_borda_frames = 0.0014
        self.borda_frame = 0.0058

        self.cor_dados_frames = '#010a1c' #Cor do frame dos gráficos e diagramas
        self.cor_ctrle_frames = '#000000' #Cor dos frames de controle
        self.cor_borda_frames = '#2d2275' #Cor da borda dos frames

        self.dados_input = [
            
            ["Spin 1: ", "Spin 2: ", "α: ", "δ: "], 
            ["J > 0: ", "J < 0: "]
        ]

        self.mar_lbl_finput_y = 0.18 #marem das labels em relação à borda superior
        self.mar_ent_finput_y = 0.15 #marem das entradas em relação à borda superior

        self.lar_entradas = 0.03 #Largura das entradas
        self.alt_entradas = 0.7 #Altura das entradas

        self.font_labels = 'verdana' #Fonte das labels
        self.cor_labels = 'white' #Cor das labels
        self.tam_labels = 9 #Tamanho da fonte das labels

        self.relx_lbl_spin1 = 0.01 #Posição da primeira label (spin 1)

        self.relm_lbl_entr = 0.00 #marem das labels em relação à respectiva entrada
        self.mar_entr_lbl = 0.015 #marem entre a entrada e a label seguinte

        self.larg_bot_input = 0.1
        self.alt_bot_input = 0.7

        self.mar_cvcb_entr = 0.013 #marem do canva do checkbox em relação à última entrada
        self.rely_cvcb = 0.0153 #posição y do canva do checkbox
        self.mar_botao_cb = 0.05 #marem do botao em relação ao último checkbox

        self.diam_checkbox = 0.013 #diâmetro do checkbox
        self.mar_lbl_canva_x = 0.016 #marem da primeira label J em relação ao último input
        self.mar_cb_canva_y = 0.0058 #marem do checkbox em relação à borda superior do canva
        self.mar_cb_lbl = 0.0073 #marem do checkbox em relação à label seguinte
        self.mar_lbl_cb = 0 #marem das labels em relação aos respectivos checkboxes

        self.alt_setas = 0.011
        self.mar_setas = 0.175
        self.rely_tit_graf = -0.1
        self.rely_tit_diag = -0.1

        self.cor_lin_ext_setas = '#6c788c' #Cor da linha externa das setas
        self.lar_lin_ext_setas = 0.000732

        self.cor_setas = 'white'

        self.ind_selects = [0, 0, 0]
        self.val_logico_cb = [False, False]

    def Widgets(self):

        #Frames

        self.frame_args = {

            'master': self.janela,
            'bd': round(self.borda_frame*self.alt_jan_pxls),
            'bg': self.cor_ctrle_frames,
            'highlightbackground': self.cor_borda_frames,
            'highlightthickness': round(self.larg_borda_frames*self.alt_jan_pxls)
        }

        self.label_args = {

            'bg': self.cor_ctrle_frames,
            'fg': self.cor_labels, 
            'font': (self.font_labels, self.tam_labels, 'bold')
        }

        self.canvas_args = {

            'bg': self.cor_ctrle_frames, 
            'highlightthickness': 0
        }

        frame_input = Frame(**self.frame_args)
        self.frame_exprs = Frame(**self.frame_args)
        self.frame_plots = Frame(**self.frame_args)

        rely_frame_grafs = self.rely_frames + self.relh_frame_input + self.rely_frame_plot_input

        frame_input.place(relx = self.relx_frames, rely = self.rely_frames, relwidth = 1 - 2*self.relx_frames, relheight = self.relh_frame_input)
        self.frame_plots.place(relx = self.relx_frames, rely = rely_frame_grafs, relwidth = 1 - 2*self.relx_frames, relheight = 1 - rely_frame_grafs - self.rely_frames)

        lista_inputs = []
        coords_checkboxes = []
        soma_relw_lbl = 0
        
        for i in range(4):

            lbl_input = Label(frame_input, text=self.dados_input[0][i], **self.label_args)
            relw_lbl_input = lbl_input.winfo_reqwidth()/self.lar_jan_pxls
            relx_lbl_input = self.relx_lbl_spin1 + soma_relw_lbl + i*(self.relm_lbl_entr + self.lar_entradas + self.mar_entr_lbl)
            soma_relw_lbl = soma_relw_lbl + relw_lbl_input     
            lbl_input.place(relx = relx_lbl_input, rely = self.mar_lbl_finput_y)
            relx_input = relx_lbl_input + relw_lbl_input + self.relm_lbl_entr
            lista_inputs.append(Entry(frame_input))
            lista_inputs[i].place(relx = relx_input, rely = self.mar_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)
        
        lar_canva_cb = (1 - relx_input - self.lar_entradas)*(1 - 2*self.relx_frames)*self.lar_jan_pxls #Largura do canva do checkbox em pixels
        alt_canva_cb = (self.relh_frame_input - 2*(self.borda_frame + self.larg_borda_frames))*self.alt_jan_pxls #Altura do canva do checkbox em pixels
        
        self.canva_checkbox = Canvas(frame_input, width = lar_canva_cb, height = alt_canva_cb, **self.canvas_args) #Criando canva

        for i in range(2):

            lbl_cb = Label(self.canva_checkbox, text=self.dados_input[1][i], **self.label_args) #Criando título para J>0
            lar_lbl_cb = lbl_cb.winfo_reqwidth() #Largura do titulo checkbox 1 em pixels

            relx_lbl_cb = (i*lar_lbl_cb + (self.mar_lbl_canva_x + i*(self.mar_lbl_cb + self.diam_checkbox + self.mar_cb_lbl))*self.lar_jan_pxls)/lar_canva_cb
                
            lbl_cb.place(relx = relx_lbl_cb, rely = 0.20) #Posicionando título do checkbox 1

            x_esq, y_esq = round((self.mar_lbl_canva_x + (i+1)*self.mar_lbl_cb + i*(self.mar_cb_lbl + self.diam_checkbox))*self.lar_jan_pxls) + (i+1)*lar_lbl_cb, round((alt_canva_cb - self.diam_checkbox*self.lar_jan_pxls)/2)
            x_dir, y_dir = x_esq + round(self.diam_checkbox*self.lar_jan_pxls), y_esq + round(self.diam_checkbox*self.lar_jan_pxls) #Coordenadas do ponto direito do checkbox 1 em pixels

            coords_checkboxes.append((x_esq, y_esq, x_dir, y_dir))
        
        self.canva_checkbox.place(relx = relx_input + self.lar_entradas, rely = 0) #Posicionando o canva checkbox na janela
        self.canva_checkbox.bind("<Button-1>", lambda event: self.SelecionarCB(event, coords_checkboxes, self.val_logico_cb))
        
        self.MarcarCB(coords_checkboxes, self.val_logico_cb)

        #Botão do input

        bt_gerar = Button(self.canva_checkbox, text="Calcular", bd=3, bg='white', fg='black', font=('verdana',8,'bold'), command = lambda: self.Input(lista_inputs)) #Criando botão
        bt_gerar.place(relx = coords_checkboxes[-1][-2]/lar_canva_cb + self.mar_botao_cb, rely = self.mar_lbl_finput_y, relwidth=self.larg_bot_input, relheight=self.alt_bot_input) #Posicionando botão

        #Canvas das setas

        lar_setas = ((3**1/2)/2)*self.alt_setas*self.lar_jan_pxls #Largura das setas em pixels
        alt_canva_setas = (self.alt_setas + 2*self.lar_lin_ext_setas)*self.lar_jan_pxls #Altura do canva das setas em pixels
        lar_canva_setas = 2*lar_setas + self.mar_setas*self.lar_jan_pxls #Largura do canva das setas em pixels
        relx_canva_bs = (1 - lar_canva_setas/self.lar_jan_pxls)/2 #Posição x relativa do canva na janela

        self.frames_select = []
        self.lbl_selects = []

        for i in range(3): 
            
            self.frames_select.append(Frame(**self.frame_args))
            canva_setas = Canvas(self.frames_select[i], width = lar_canva_setas, height = alt_canva_setas, **self.canvas_args)
            canva_setas.place(relx = relx_canva_bs, rely = 0)  #Posicionando primeiro canva
            self.lbl_selects.append(Label(canva_setas, text = '', **self.label_args)) #Criando primeiro título

            for j in range(2):

                x1, y1 = j*lar_canva_setas, self.alt_setas*self.lar_jan_pxls/2 #Coordenadas do ponto direito da seta direita em pixels
                x2, y2 = x1 - (2*j-1)*lar_setas, 0 #Coordenadas do ponto superior da seta direita em pixels
                x3, y3 = x1 - (2*j-1)*lar_setas, alt_canva_setas #Coordenadas do ponto inferior da seta direita em pixels
                seta = canva_setas.create_polygon([x1,y1,x2,y2,x3,y3], fill=self.cor_setas, outline=self.cor_lin_ext_setas, width=self.lar_lin_ext_setas, tags=str(i))
                canva_setas.tag_bind(seta, '<ButtonPress-1>', self.PressionarSeta)
                canva_setas.tag_bind(seta, '<ButtonRelease-1>', self.SoltarSeta)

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
                espaçamento = round(0.0047*self.lar_jan_pxls)

                self.canva_checkbox.create_oval(centro_cb_x - espaçamento, centro_cb_y - espaçamento, centro_cb_x + espaçamento, centro_cb_y + espaçamento, outline="black", width=0, fill="black", tags="circulo interno") #e o círculo interno é criado com uma marem especificada

            else: self.canva_checkbox.delete("circulo interno") #limpando o canva dos checkboxes

    def PressionarSeta(self, evento):
        
        canva_setas = evento.widget #canva que contém a seta pressionada
        id_seta = canva_setas.find_closest(evento.x, evento.y)[0]
        canva_setas.itemconfig(id_seta, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        canva_setas.move(id_seta, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSeta(self, evento):

        canva_setas = evento.widget
        id_seta = canva_setas.find_closest(evento.x, evento.y)[0]
        id_canva_setas = int(canva_setas.gettags(id_seta)[0])
     
        self.ind_selects[id_canva_setas] = (self.ind_selects[id_canva_setas] + 2*id_seta - 3)%len(self.resultado.dados_plot[id_canva_setas][self.ind_selects[0] if id_canva_setas==1 else 0])
        self.ind_selects = [self.ind_selects[i] if i<=id_canva_setas else 0 for i in range(3)]
        canva_setas.itemconfig(id_seta, fill='white')  #Restaura a cor original
        canva_setas.move(id_seta, 0, -2)  #Move o triângulo de volta para cima
        self.Plot_Dados(self.ind_selects)

    def Plot_Dados(self, ind_selects):
        
        rely_frame_select_1 = self.relh_frame_input + self.rely_frames + self.rely_frame_selects
        rely_frame_select_2 = rely_frame_select_1 + self.relh_frame_setas + self.rely_frame_selects
        rely_frame_select_3 = rely_frame_select_2 + self.relh_frame_setas + self.rely_frame_selects
        rely_frame_exprs = rely_frame_select_2 + self.relh_frame_setas + self.rely_frame_plot_input

        self.frames_select[0].place(relx = self.relx_frames, rely = rely_frame_select_1, relwidth = 1 - 2*self.relx_frames, relheight = self.relh_frame_setas)
        self.frames_select[1].place(relx = self.relx_frames, rely = rely_frame_select_2, relwidth = 1 - 2*self.relx_frames, relheight = self.relh_frame_setas)
        
        self.lbl_selects[0].config(text = self.resultado.dados_plot[0][0][ind_selects[0]])
        self.lbl_selects[1].config(text = self.resultado.dados_plot[1][ind_selects[0]][ind_selects[1]])

        self.lbl_selects[0].place(relx = (1 - self.lbl_selects[0].winfo_reqwidth()/self.lbl_selects[0].master.winfo_width())/2, rely = self.rely_tit_diag)
        self.lbl_selects[1].place(relx = (1 - self.lbl_selects[1].winfo_reqwidth()/self.lbl_selects[1].master.winfo_width())/2, rely = self.rely_tit_diag)

        self.frame_exprs.place(relx = self.relx_frames, rely = rely_frame_exprs, relwidth = 1 - 2*self.relx_frames, relheight = ind_selects[0]*self.relh_frame_exprs)

        if ind_selects[0]: 

            rely_frame_plots = rely_frame_exprs + self.relh_frame_exprs + self.rely_frame_plot_input
            alt_frame_select_3 = 0

            self.resultado.PlotFuncao(ind_selects[1], self.frame_exprs)
            #self.resultado.PlotGrafico(ind_selects[1], self.frame_plots)

        else: 

            if ind_selects[1] and len(self.sistema.Hamiltoniano())>2:
                
                rely_frame_plots = rely_frame_select_3 + self.relh_frame_setas + self.rely_frame_plot_input
                alt_frame_select_3 = self.relh_frame_setas

                self.lbl_selects[2].config(text = self.resultado.dados_plot[2][0][ind_selects[2]])
                self.lbl_selects[2].place(relx = (1 - self.lbl_selects[2].winfo_reqwidth()/self.lbl_selects[2].master.winfo_width())/2, rely = self.rely_tit_graf)

                self.resultado.PlotEnergia([ind_selects[1], ind_selects[2]], self.frame_plots)

            else:

                rely_frame_plots = rely_frame_select_2 + self.relh_frame_setas + self.rely_frame_plot_input
                alt_frame_select_3 = 0

                self.resultado.PlotEnergia([ind_selects[1], 0], self.frame_plots)

        self.frame_plots.place(relx = self.relx_frames, rely = rely_frame_plots, relwidth = 1 - 2*self.relx_frames, relheight = 1 - rely_frame_plots - self.rely_frames)
        self.frames_select[2].place(relx = self.relx_frames, rely = rely_frame_select_3, relwidth = 1 - 2*self.relx_frames, relheight = alt_frame_select_3)

    def Input(self, inputs):

        #Dados de entrada (input)

        try:

            #dados_inputs = [Rational(input.get()) for input in inputs]

            dados_inputs = [Rational('1/2'), Rational('1/2'), Rational('1'), Rational('0')]
            
            valor_logico = self.val_logico_cb[0]

            condicoes = [

                4*float(dados_inputs[0])%2==0,
                4*float(dados_inputs[1])%2==0,
                0<float(dados_inputs[0])<=1,
                0<float(dados_inputs[1])<=1,
                dados_inputs[2]>=0,
                dados_inputs[3]>=0

            ]
            
            if not all(condicoes): raise ValueError("Os spins devem ser inteiros ou semi-inteiros positivos e menores ou iguais a 1 e as constantes de interação devem ser não negativas!")
            else: 
                
                self.sistema = Sistema(conj_spins = [dados_inputs[0], dados_inputs[1]], bool_sinal_J = valor_logico, int_inter_abs = [dados_inputs[2], dados_inputs[3]])
                self.resultado = Resultados(self.sistema)
                self.Plot_Dados([0,0,0])
         
        except ValueError as ve: messagebox.showerror("Erro", f"Valor(es) incorreto(s).\nDetalhes do erro: {ve}")

interface = Interface('USUARIO').Widgets()
