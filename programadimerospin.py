#DETERMINAÇÃO DO COMPORTAMENTO MAGNÉTICO DE UM SISTEMA DE DÍMEROS DESACOPLADOS DE SPINS SUJEITOS À INTERAÇÃO DE TROCA + INTERAÇÃO DIPOLAR

#importando funções e bibliotecas

from sympy.physics.matrices import Matrix
from sympy.physics.quantum import TensorProduct, InnerProduct, Dagger, Ket
from sympy.physics.quantum.cg import CG
from sympy.physics.quantum.spin import JzKet
from sympy.core.containers import Tuple
from sympy.core.numbers import Rational, Half
from sympy import *
from sympy.core.numbers import Exp1
from sympy import E, exp
from tkinter import Tk, messagebox, Frame, Canvas, Button, Label, Entry
from matplotlib import rcParams
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
from collections import namedtuple
from itertools import combinations, chain
from matplotlib.figure import Figure
import threading
import tkinter.font as tkfont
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
            
            r'S_{A}': ['U', 'Energia interna'],
            r'S_{B}': ['S', 'Entropia'],
            r'S_{C}': ['F', 'Energia livre de Helmholtz'],
            r'S_{D}': ['c', 'Calor específico'],
            r'S_{E}': ['M', 'Magnetização'],
            r'S_{F}': [r'\chi', 'Susceptibilidade magnética'],
            r'S_{G}': [r'\mu_{0}', 'Momento do magnético do spin'],
            r'S_{H}': ['N', 'Número de dímeros'],
            r'S_{I}': ['g', 'Constante giromagnética'], 
            r'S_{J}': [r'\mu_{B}', 'Momento do campo magnético'],
            r'S_{K}': [r'k_{B}', 'Constante de Boltzmann'],
            r'S_{L}': ['J', 'Constante de troca'],
            r'S_{M}': ['T', 'Temperatura'],
            r'S_{N}': [r'\beta', 'Fator beta'], #Fator β = 1/(k_{B}*T)
            r'S_{O}': ['x', 'x'] #x = k_{B}*T/J              
        }

    def CriarSimb(self, simb): #ESSA FUNÇÃO CRIA UM NOVO SÍMBOLO A PARTIR DE UM NOME E PROPRIEDADES

        ind_simb, props_simb = simb #Separando o nome do símbolo e suas propriedades

        symbol_args = { #Criando dicionário com as propriedades do símbolo

            'real': props_simb[0], #Propriedade real
            'constant': props_simb[1], #Propriedade constante
            **({'positive': True} if props_simb[2] else {'negative': True}), #Propriedade sinal
            'commutative': props_simb[3] #Propriedade comutativa
        }

        return Symbol(list(self.simbols)[ind_simb], **symbol_args)

    def AtribArg(self, arg):

        nome_arg = arg.name if isinstance(arg, Symbol) else None
        tipo_arg = Number if arg.is_Number else type(arg)
        var_arg = 'const' if arg.assumptions0.get('constant')==True else 'var' if arg.assumptions0.get('constant')==False else None

        for sinal in ["is_positive", "is_negative", "is_nonpositive", "is_nonnegative", "is_zero"]:

            if getattr(arg, sinal):
                
                sinal_arg = sinal
                break

            else: sinal_arg = None

        atributo = namedtuple("formato", ["nome", "tipo", "var", "sinal"])

        return atributo(nome = nome_arg, tipo = tipo_arg, var = var_arg, sinal = sinal_arg)

    def FiltrarArgs(self, arg, filts_args_pows):

        dict_const_args, dict_var_args = {}, {}
        arg = arg if isinstance(arg, Mul) else Mul(*[arg, 1], evaluate=False)

        for arg_int in arg.args:

            if arg_int==1: continue
            else: partes_arg_int = list(arg_int.as_base_exp())

            if filts_args_pows:

                for filt_args_pows in filts_args_pows.items():

                    parte_encontrada = []

                    for i, args_parte_pow in enumerate(filt_args_pows):

                        part_arg = partes_arg_int[i]
                        tupla_parte = args_parte_pow if type(args_parte_pow) in [tuple, frozenset] else (args_parte_pow, )
                        atrib_arg = self.AtribArg(part_arg)
                        nom_arg, tip_arg, var_arg, sin_arg = atrib_arg.nome, atrib_arg.tipo, atrib_arg.var, atrib_arg.sinal
                        atribs = [part_arg, nom_arg, tip_arg, var_arg, sin_arg, (tip_arg, sin_arg)]

                        if tupla_parte and not any(atrib in tupla_parte for atrib in atribs): 
                        
                            if type(tupla_parte)==tuple: continue
                            else: parte_encontrada.append(partes_arg_int[i])

                        else: 
                        
                            if type(tupla_parte)==tuple: parte_encontrada.append(partes_arg_int[i])
                            else: continue

                    if parte_encontrada==partes_arg_int: 
                        
                        if any(simb.assumptions0.get('constant')==False for simb in arg_int.free_symbols): dict_var_args.update(dict([partes_arg_int]))
                        else: dict_const_args.update(dict([partes_arg_int]))

                    else: continue

            else:

                if any(simb.assumptions0.get('constant') == False for simb in arg_int.free_symbols) or arg_int.is_Number: dict_var_args.update(dict([partes_arg_int]))
                else: dict_const_args.update(dict([partes_arg_int]))

        result_formato = namedtuple("formato", ["expr", "dict", "const", "func"])

        expr_const_args = arg.func(*[Pow(base, expo, evaluate=expo==1 or base==E) for base, expo in dict_const_args.items()], evaluate=False) if dict_const_args else S(1)
        expr_var_args = arg.func(*[Pow(base, expo, evaluate=expo==1 or base==E) for base, expo in dict_var_args.items()], evaluate=False) if dict_var_args else S(1)

        return result_formato(expr = Mul(expr_const_args, expr_var_args, evaluate=expr_const_args==1 or expr_var_args==1), const = expr_const_args, func = expr_var_args, dict = dict_const_args | dict_var_args)
    
    def FormatExpr(self, arg, var):

        if not isinstance(arg, Basic) or not arg.args: arg_sympy, arg_latex = arg, sp.latex(arg)
        else:

            novos_args = [self.FormatExpr(arg_int, var).sympy for arg_int in arg.args]
            arg_alt = self.Alteracoes(arg.func(*[var if arg_int.assumptions0.get('constant')==False else arg_int for arg_int in novos_args]))
            arg_sympy, arg_latex = arg_alt.sympy, arg_alt.latex

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)

    def Alteracoes(self, arg):
 
        if arg.is_Add:

            if arg.find(lambda arg_int: arg_int.is_Pow and arg_int.base.is_Add and arg_int.exp.is_negative):

                args_somas = [
                                Add(*[arg_int_soma*Mul(*arg_soma.args[:-1]) for arg_int_soma in arg_soma.args[-1].args]) 
                                if isinstance(arg_soma, Mul) and isinstance(arg_soma.args[-1], Add) 
                                else arg_soma for arg_soma in arg.args
                            ]
                
                frac_som = self.SomarFracao(Add(*args_somas))
                arg_sympy, arg_latex = frac_som.sympy, frac_som.latex
        
            else: 
                
                soma_fat = self.FatorarSoma(arg, False)         
                arg_sympy, arg_latex = soma_fat.sympy, soma_fat.latex[0]

        elif arg.is_Mul:

            if any(arg_mul.is_Pow and arg_mul.base.is_Add and arg_mul.exp.is_negative for arg_mul in arg.args):
                            
                if arg.has(log): arg_sympy, arg_latex = arg, sp.latex(arg)
                else: 
                    
                    arg_agrup = self.AgruparPotencias(arg)
                    arg_sympy, arg_latex = arg_agrup.sympy, arg_agrup.latex

            else:

                if self.FiltrarArgs(arg, {Add: Number}).dict:

                    soma_fat = self.FatorarSoma(Add(*[arg_soma*Mul(*arg.args[:-1]) for arg_soma in arg.args[-1].args]), False)              
                    arg_sympy, arg_latex = soma_fat.sympy, soma_fat.latex[0]
                
                else: 
                    
                    arg_agrup = self.AgruparPotencias(arg)
                    arg_sympy, arg_latex = arg_agrup.sympy, arg_agrup.latex

        else: arg_sympy, arg_latex = arg, sp.latex(arg)

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)

    def AgruparPotencias(self, arg):

        arg = Mul(*arg.args) if arg.is_Mul else arg
        num, den = self.SepararFracao(arg)
        arg_num_numer, arg_num_denom = self.FiltrarArgs(num, {Number: Number}).expr, self.FiltrarArgs(den, {Number: Number}).expr
        arg_simbs_num, arg_simbs_den = self.FiltrarArgs(num, {Symbol: Number}), self.FiltrarArgs(den, {Symbol: Number})
        arg_func_num_sympy, arg_func_den_sympy = num/(arg_simbs_num.expr*arg_num_numer), den/(arg_simbs_den.expr*arg_num_denom)
        razao_func_sympy = arg_func_num_sympy/arg_func_den_sympy
        arg_simbs = arg_simbs_num.expr/arg_simbs_den.expr
        arg_num, args_simb = Rational(arg_num_numer/arg_num_denom), self.FiltrarArgs(arg_simbs, {Symbol: Number}).dict.items()

        if args_simb and razao_func_sympy.has(Add):

            args_pow_arg = {}
            reversed = False

            for arg_base, arg_expo in args_simb:

                if arg_expo in args_pow_arg: args_pow_arg[arg_expo] = args_pow_arg[arg_expo]*arg_base           
                else:
                    
                    if -arg_expo in args_pow_arg:
                        
                        if arg_expo>0: args_pow_arg.update({arg_expo: arg_base/args_pow_arg.pop(-arg_expo)})
                        else: args_pow_arg[-arg_expo] = args_pow_arg[-arg_expo]/arg_base

                    else: args_pow_arg.update({arg_expo: arg_base})

            if arg_func_num_sympy.is_Add and arg_num.is_Rational and not arg_num.is_Integer: 
                    
                fator_razao_func = 1

                if 1 in args_pow_arg and self.FiltrarArgs(args_pow_arg[1], {Symbol: 'is_negative'}).dict: arg_num_sympy, arg_num_latex, args_pow_arg[1] = 1, '', args_pow_arg[1]*arg_num
                else: arg_num_sympy, arg_num_latex = arg_num, sp.latex(arg_num)
                
                args_pow = [Pow(args_pow_arg[expo], expo, evaluate=expo==1) for expo in args_pow_arg]

            else:

                fator_razao_func = 1 if arg_func_num_sympy.is_Add else abs(arg_num)
                fator_num = arg_num/fator_razao_func
                arg_num_sympy, arg_num_latex = 1, ''

                if 1 in args_pow_arg: args_pow = [Pow(args_pow_arg[expo]*fator_num if expo==1 else args_pow_arg[expo], expo, evaluate=expo==1) for expo in args_pow_arg]
                else: args_pow = bool(fator_num-1)*[fator_num] + [Pow(args_pow_arg[expo], expo, evaluate=expo==1) for expo in args_pow_arg]
                    
            expo = self.FiltrarArgs(list(arg.find(exp))[0].exp if arg.has(exp) else 1, {Symbol: Number})
            args_var = list(self.FiltrarArgs(arg_simbs, {'var': Number}).dict.items())
            expo_pot = Pow(expo.expr, -args_var[0][1], evaluate=args_var[0][1]==-1) if args_var else S(1)
            args_pow_2 = []
            mul_args = 1

            for arg in args_pow:

                arg_mod = arg if arg.is_Symbol else arg.func(*arg.args)

                if self.FiltrarArgs(arg_mod, {symbol: Number for symbol in expo.dict}).dict: mul_args = mul_args*arg_mod
                else: args_pow_2.append(arg)
  
            arg_comb = mul_args/expo_pot
            args_pow_2 = args_pow_2 + ([] if arg_comb==1 else [arg_comb])

            fator_J = self.FiltrarArgs(Mul(*args_pow_2), {Number: (), r'S_{L}': (1, -1)}).expr
            sinal_fator = -1 if fator_J.has(Symbol) and fator_J.is_negative else 1

            mul_pow_sympy, mul_pow_latex = Mul(Mul(*args_pow_2, evaluate=False), sinal_fator, evaluate=sinal_fator==1), arg_num_latex + sp.latex(Mul(*args_pow, evaluate=False))
                      
            arg_func = fator_razao_func*razao_func_sympy
            arg_func_sympy, arg_func_latex = Mul(expo_pot, sinal_fator*arg_num_sympy*arg_func, evaluate=expo_pot==1), sp.latex(arg_func)  
            somas = sorted(list(arg_func.find(Add)), key=lambda soma: not self.FatorarSoma(soma, False).latex[1])

            for soma in somas:

                soma_latex, reversed = self.FatorarSoma(soma, reversed).latex
                arg_func_latex = arg_func_latex.replace(sp.latex(soma), soma_latex)

            arg_sympy, arg_latex = Mul(mul_pow_sympy, arg_func_sympy, evaluate=mul_pow_sympy==1), mul_pow_latex + arg_func_latex

        else: arg_sympy, arg_latex = arg, sp.latex(arg)

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)

    def FatorarSoma(self, arg, reverse): #ESSA FUNÇÃO EXTRAI O FATOR COMUM DE UMA SOMA DE EXPONENCIAIS
            
        if isinstance(arg, Add):

            if not arg.has(log) and not arg.find(lambda arg_int: arg_int.is_Pow and arg_int.base.is_Add and arg_int.exp<0):

                lista_exps = [self.FiltrarArgs(arg_soma, {}).dict[E] if arg_soma.has(exp) else 0 for arg_soma in arg.args]
                max_exp = max(lista_exps) #Maior expoente da soma
                fator_exp = 1 if max_exp<=0 else exp(max_exp)
                arg_fat = factor_terms(arg, clear=True)
                fator_comum = self.FiltrarArgs(arg_fat, {frozenset((Add, E)): ()}).expr
                razao_exps = [arg_soma/(fator_comum*fator_exp) for arg_soma in arg.args]
                razao_exps_ord = sorted(razao_exps, key=lambda p: list(p.find(exp))[0].exp if p.has(exp) else 0)
                razao_exps_sympy, reverter_sinal = (list(reversed(razao_exps_ord)), True) if self.FiltrarArgs(razao_exps_ord[0], {Number: Number}).expr<0 else (
                                                    list(reversed(razao_exps_ord)), False) if reverse else (
                                                    razao_exps_ord, False)
                razao_exps_latex = [sp.latex(exp_sympy) for exp_sympy in razao_exps_sympy]
                fator_comum_sympy = fator_comum*fator_exp
                func_sympy, func_latex = Add(*razao_exps_sympy), ' + '.join(razao_exps_latex).replace('+ -', '-') 
                arg_sympy = Mul(fator_comum_sympy, func_sympy, evaluate=fator_comum_sympy==1)
                arg_latex = (sp.latex(arg_sympy).replace(sp.latex(func_sympy), func_latex), reverter_sinal)

            else:

                fator_comum = self.FatorComum(arg.args)
                args_soma_sympy, args_soma_latex = [], []

                for arg_soma in arg.args:

                    arg_soma_novo = self.AgruparPotencias(arg_soma/fator_comum)
                    arg_soma_sympy, arg_soma_latex = arg_soma_novo.sympy, arg_soma_novo.latex
                    arg_num = self.FiltrarArgs(expand(arg_soma_sympy), {Number: Number}).expr
                    arg_num_0 = self.FiltrarArgs(expand(arg_soma_sympy), {Number: Number}).expr if args_soma_sympy else arg_num
                    ind = (0 if arg_num>0 and arg_num_0<0 else len(args_soma_latex)) if arg_soma_sympy.has(log) else (len(args_soma_latex) if arg_num<0 else 0)

                    args_soma_latex.insert(ind, arg_soma_latex)
                    args_soma_sympy.append(arg_soma_sympy)

                fator_soma = self.FatorComum(args_soma_sympy)
                fator_sympy, fator_latex = fator_soma*fator_comum, sp.latex(fator_comum) if abs(fator_comum)!=1 else (1-fator_comum)/2*'-'

                fator_J = self.FiltrarArgs(fator_sympy, {Number: (), r'S_{L}': (1, -1)}).expr
                sinal_fator = -1 if fator_J.has(Symbol) and fator_J.is_negative else 1

                fator_sympy = sinal_fator*fator_sympy

                soma_sympy, soma_latex = Add(*[self.AgruparPotencias(sinal_fator*arg_soma/fator_soma).sympy for arg_soma in args_soma_sympy]), ' + '.join(args_soma_latex).replace('+ -', '-').join([r'\left(', r'\right)'])
                arg_sympy, arg_latex = Mul(fator_sympy, soma_sympy, evaluate=fator_sympy==1), (fator_latex + soma_latex, True)

        elif isinstance(arg, Mul): 

            args_simb = self.FiltrarArgs(arg, {(Number, Symbol): Number}).expr
            arg_func = arg/args_simb
            arg_sympy = Mul(args_simb, arg_func, evaluate=args_simb==1 or arg_func==1)
            arg_latex = (sp.latex(arg_sympy), False)

        else: arg_sympy, arg_latex = arg, (sp.latex(arg), False)

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)
    
    def FatorarFracao(self, arg):
        
        if isinstance(arg, Mul) and self.FiltrarArgs(arg, {Add: 'is_negative'}).dict and not arg.args[-1].find(lambda arg_int: arg_int.is_Pow and arg_int.base.is_Add and arg_int.exp.is_negative):

            num, den = self.SepararFracao(arg)
            num_fat, den_fat = self.FatorarSoma(num, False), self.FatorarSoma(den, False)
            num_sympy, den_sympy = num_fat.sympy, den_fat.sympy
            razao_sympy = num_sympy/den_sympy
            arg_sympy, arg_latex = razao_sympy, sp.latex(razao_sympy)
        
        else: arg_sympy, arg_latex = arg, sp.latex(arg)

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)

    def SepararFracao(self, arg):

        if arg.is_Mul:

            arg = Mul(*arg.args)

            arg_number = self.FiltrarArgs(arg, {Number: Number}).expr
            num_arg_number, den_arg_number = fraction(arg_number)
            arg_func_num = self.FiltrarArgs(arg, {(E,): (), frozenset((Number,)): 'is_positive'}).dict
            arg_func_den = self.FiltrarArgs(arg, {frozenset((E,)): 'is_negative'}).dict
            args_func_num = ({} if num_arg_number==1 else {num_arg_number: 1}) | arg_func_num
            args_func_den = ({} if den_arg_number==1 else {den_arg_number: -1}) | arg_func_den
            num = Mul(*[base**expo for (base, expo) in args_func_num.items()], evaluate=False)
            den = Mul(*[base**(-expo) for (base, expo) in args_func_den.items()], evaluate=False)
   
            return (num, den)

        else: return (arg, 1) 

    def SomarFracao(self, arg):

        partes_args = {}
        
        for arg_add in arg.args:

            num_arg, den_arg = self.SepararFracao(arg_add)

            if den_arg in partes_args: partes_args[den_arg] = partes_args[den_arg] + num_arg
            else: partes_args.update({den_arg: num_arg})

        num_soma_frac, den_soma_frac = 0, 1

        for den_frac, num_frac in partes_args.items():

            den_soma_frac = self.FatorarSoma(den_soma_frac, False).sympy
            fator_comum = self.FatorComum([den_soma_frac, den_frac])

            num_soma_frac = Mul(num_soma_frac, den_frac, evaluate=num_soma_frac==1 or den_frac==1)/fator_comum + Mul(den_soma_frac, num_frac, evaluate=den_soma_frac==1 or num_frac==1)/fator_comum
            den_soma_frac = den_soma_frac*den_frac/fator_comum

        num_soma_frac = expand(num_soma_frac)

        if num_soma_frac.is_Add:

            arg_log, arg_exp = 0, 0

            for arg_soma in num_soma_frac.args:

                if arg_soma.has(log): arg_log = arg_log + arg_soma
                else: arg_exp = arg_exp + arg_soma

            soma_fat = self.FatorarSoma(self.FatorarFracao(arg_log/den_soma_frac).sympy + self.FatorarFracao(arg_exp/den_soma_frac).sympy, False)
            arg_sympy, arg_latex = soma_fat.sympy, soma_fat.latex[0]

        else: 
            
            soma_frac = self.FatorarFracao(num_soma_frac/den_soma_frac)
            arg_sympy, arg_latex = soma_frac.sympy, soma_frac.latex

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)
    
    def FatorComum(self, lista_exprs):

        gcd_num = self.FiltrarArgs(lista_exprs[0], {Number: Number}).expr
        bases = set(self.FiltrarArgs(lista_exprs[0]/gcd_num, {}).dict.keys())
        args_pow = []

        for expr in lista_exprs:

            arg_num = self.FiltrarArgs(Mul(*expr.args) if isinstance(expr, Mul) else expr, {Number: Number}).expr

            if gcd_num==arg_num or (gcd_num.is_integer and arg_num.is_integer): gcd_num = -gcd(gcd_num, arg_num) if gcd_num<0 and arg_num<0 else gcd(gcd_num, arg_num)      
            else: gcd_num = -1 if gcd_num<0 and arg_num<0 else 1

            arg_pow = self.FiltrarArgs(expr, {}).dict

            args_pow.append(arg_pow)
            bases = bases & set(arg_pow.keys())
            
        args_pow = Mul(*[base**min([arg_pow[base] for arg_pow in args_pow]) for base in bases])

        return Mul(gcd_num, args_pow, evaluate=abs(gcd_num)==1 or args_pow==1)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   

class Sistema:

    def __init__(self, conj_spins, bool_sinal_J, int_inter_abs):

        self.spins = conj_spins
        self.bool_sinal_J = bool_sinal_J
        self.int_inter_abs = int_inter_abs
        self.expr = Expressões()
        self.J = self.expr.CriarSimb([11, (True, True, self.bool_sinal_J, True)]) #Constante de troca com real = True, constant = True, sinal = True, comutative = True

    def Hamiltoniano(self): #ESSA FUNÇÃO CALCULA O HAMILTONIANO DO SISTEMA NA BASE ACOPLADA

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

        H_hei = -self.J*comb_ops_ba #Hamiltoniano de Heisenberg
        H_zmn = self.int_inter_abs[0]*self.J*self.Sz #Hamiltoniano de Zeeman
        H_dip = self.int_inter_abs[1]*self.J*(prod_comp_z_ba - smp.Rational(1,3)*comb_ops_ba) #Hamiltoniano dipolar axial

        #Lista dos hamiltonianos das interações:
  
        return {

            'H': H_hei,
            **({'Z': H_zmn} if self.int_inter_abs[0] else {}),
            **({'D': H_dip} if self.int_inter_abs[1] else {})
        }

    def Propriedades(self, ind): #ESSE MÉTODO CALCULA AS PROPRIEDADES MAGNÉTICAS E TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO

        #Criando símbolos

        const_bool = (True, True, True, True) #real = True, constant = True, sinal = True, comutative = True
        var_dep_bool = (True, False, True, True) #real = True, constant = False, sinal = True, comutative = True
        var_indep_bool = (True, False, None, True)

        U = self.expr.CriarSimb([0, var_indep_bool]) #Energia interna
        S = self.expr.CriarSimb([1, var_indep_bool]) #Entropia
        F = self.expr.CriarSimb([2, var_indep_bool]) #Energia livre de Helmholtz
        c = self.expr.CriarSimb([3, var_indep_bool]) #Calor específico
        M = self.expr.CriarSimb([4, var_indep_bool]) #Magnetização
        χ = self.expr.CriarSimb([5, var_indep_bool]) #Susceptibilidade magnética
        N = self.expr.CriarSimb([7, const_bool]) #Número de dímeros
        g = self.expr.CriarSimb([8, const_bool]) #Constante giromagnética
        μB = self.expr.CriarSimb([9, const_bool]) #Magneton de Bohr
        kB = self.expr.CriarSimb([10, const_bool]) #Constante de Boltzmann
        T = self.expr.CriarSimb([12, var_dep_bool]) #Temperatura
        β = self.expr.CriarSimb([13, var_dep_bool]) #Fator β = 1/(kB*T)
        x = self.expr.CriarSimb([14, var_dep_bool]) #x = kB*T/J

        #Função de partição canônica

        H_inters = list(self.Hamiltoniano().values()) #Hamiltonianos das interações
        H = sum(H_inters, zeros(*H_inters[0].shape)) #Hamiltoniano total
        exp_H = exp(-β*H) #Matriz exponencial do Hamiltoniano
        Z = (exp_H.trace()) #Função de partição canônica para um sistema de N dímeros desacoplados

        #Média e variância dos momentos magnéticos

        ρ = exp_H/Z #Matriz densidade
        µz = -g*μB*self.Sz #Representação matricial do momento magnético dos spins na direção z

        #Propriedades termodinâmicas e magnéticas
 
        Ei = N*(H*ρ).trace()
        En = -N*kB*(ρ*ρ.log()).trace()
        Eh = Ei - En/(kB*β)
        Ce = -β*diff(En, β)
        Ma = (µz*ρ).trace()
        Sm = β*((µz**2*ρ).trace() - Ma**2)

        fator_beta = 1/(kB*T)
        simb, expr = list(zip([U, S, F, c, M, χ], [Ei, En, Eh, Ce, Ma, Sm]))[ind]

        expr_latex_form = self.expr.FormatExpr(expr, fator_beta).latex
        func_sympy_form = self.expr.FormatExpr(expr, 1/(abs(self.J)*x)).sympy

        fator_simb = self.expr.FiltrarArgs(func_sympy_form, {}).const
        fator_func = self.expr.FiltrarArgs(func_sympy_form, {}).func

        formato = namedtuple("formato", ["exprlatex", "func"])

        return formato(exprlatex = (simb, expr_latex_form), func = (fator_simb, fator_func, x, 1/(abs(self.J)*fator_beta)))
        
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
        self.H_inters = self.sistema[0].Hamiltoniano()
        self.expr = Expressões()
        self.base_acoplada = Descrição(self.sistema[0].spins).BaseAcoplada()
        self.dados_plot = [

            [['Distribuição de energia', 'Propriedades termodinâmicas']], 
            [['Hamiltoniano', 'Diagrama de energias'], [list(self.expr.simbols.values())[i][1] for i in range(6)]],
            [[' | '.join(self.CombInters(i).nvlkey.keys()) for i in range(2)]] if len(self.H_inters)==3 else [] 
        ]

        #PARÂMETROS DE AJUSTE DO DIAGRAMA

        #Figura

        self.figsize_diag = (8, 2) #Tamanho da figura do diagrama
        self.dpi_diag = 100 #DPI do diagrama
        self.cor_figuras = '#010a1c' #cor de fundo da figura
        self.mar_hori_diag = 0.00 #margem horizontal da janela do diagrama
        self.mar_base_diag = 0.05 #margem da base da janela do diagrama
        self.mar_topo_diag = 0.05 #margem da altura da janela do diagrama

        #Eixo x

        self.min_x_diag, self.max_x_diag = 0, 10 #Limites de plotagem para o eixo x
        self.dif_x_diag = self.max_x_diag - self.min_x_diag #Diferença entre os limites do eixo 

        #Linhas de nível

        self.lar_colunas = 0.15*self.dif_x_diag #Largura das colunas
        self.esp_colunas = 0.15*self.dif_x_diag #Espaçamento entre as colunas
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

        #Texto
        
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

        self.cor_fd_expr = '#010212'
        self.cor_bd_fd_expr = self.cor_bd_fd_H
        self.transp_fd_expr = self.transp_fd_H

        #PARÂMETROS DE AJUSTE DO GRÁFICO

        #Figura

        self.figsize_graf = (6, 6) #Tamanho da figura do gráfico
        self.dpi_graf = 100 #DPI do gráfico

        self.mar_hori_graf = 0.3
        self.mar_base_graf = 0.2
        self.mar_topo_graf = 0.05
        self.cor_curva_graf = ['#bff4ff',
                               '#ffbfbf']
        self.cor_fundo_graf = '#010212'
        self.transp_fd_graf = 0.7

        #Eixos

        self.min_x_graf = 0 #Limite inferior do eixo x
        self.max_x_graf = 5 #Limite superior do eixo x
        self.res_x_graf = 0.025 #Resolução do eixo x

        #PARÂMETROS DE AJUSTE DA tool_tip

        self.dpi_tool_tip = 100 #DPI da tool_tip
        self.mar_box_tool_tip = 0.04 #Margem da caixa de texto da tool_tip
        self.font_tool_tip = 'Verdana' #Fonte do texto da tool_tip
        self.tam_tool_tip = 8 #Tamanho do texto da tool_tip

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

            x_inicial = (self.min_x_diag + self.max_x_diag + (2*ind_col - len(niveis_inters))*(self.lar_colunas + self.esp_colunas) + self.esp_colunas)/2
            x_final = x_inicial + self.lar_colunas
            x_med = (x_inicial + x_final)/2
            
            for ind_nvl, nvl in enumerate(niveis_inters[leg_col].keys()):

                nivel_coords_x = [x_inicial, x_final]
                nivel_coords_y = 2*[self.expr.FiltrarArgs(nvl, {Number: ()}).expr]
                str_tex_nvl = self.ExpressãoTeX([f"E_{ind_nvl + 1} = ", nvl])
                str_tex_ket = self.ExpressãoTeX(['', niveis_inters[leg_col][nvl]])

                eixos_energia.plot(nivel_coords_x, nivel_coords_y, marker = None, color = self.cor_lin_nvl[ind_col], linewidth = self.lar_lin_nivel)
                eixos_energia.text(x_inicial - self.mar_txt_nvl, self.expr.FiltrarArgs(nvl, {Number: ()}).expr, str_tex_nvl, fontsize=self.tam_txt_nvl, fontweight='bold', 
                                        color = self.cor_txt_nvl[ind_col], ha='right', va='center', bbox=dict(facecolor=self.cor_fd_nvl, 
                                        edgecolor=self.cor_bd_fd_ket, boxstyle=f'round,pad={self.tam_fd_txt}', alpha=self.tra_fd_nvl))
                eixos_energia.text(x_med, self.expr.FiltrarArgs(nvl, {Number: ()}).expr + self.mar_txt_ket*(self.max_energia - self.min_energia), str_tex_ket, fontsize=self.tam_txt_ket, fontweight='bold', 
                                        color = self.cor_txt_ket, ha='center', va='bottom', bbox=dict(facecolor=self.cor_fd_txt, edgecolor=self.cor_bd_fd_ket, 
                                        boxstyle=f'round,pad={self.tam_fd_txt}', alpha=self.tra_fd_ket))

            eixos_energia.text(x_med/self.dif_x_diag, self.rely_leg_cols, leg_col, fontdict = dict(fontsize = self.tam_leg_cols, fontweight='bold', color = self.cor_leg_col, family=self.font_txt), 
                                    ha='center', va='center', bbox=dict(facecolor=self.cor_fd_leg_col, edgecolor=self.cor_bd_fd_ket, boxstyle='round,pad='+str(self.tam_fd_txt), alpha=self.tra_fd_leg_col), 
                                    transform=eixos_energia.figure.transFigure)

    def LinhasTracejadas(self, niveis_inters, eixos_energia):

        for ind_col, col in enumerate(list(niveis_inters.values())[:-1]):

            for est in col.keys():

                x_final_lin = (self.min_x_diag + self.max_x_diag + (2*(ind_col + 1) - len(niveis_inters))*(self.lar_colunas + self.esp_colunas) - self.esp_colunas)/2 #Coordenada x final das linhas inicializada

                for i in range(2):

                    x_inicial_lin, x_final_lin = x_final_lin, x_final_lin + self.esp_colunas/2

                    coords_x_linha = [x_inicial_lin, x_final_lin]
                    coords_y_linha = [float(self.expr.FiltrarArgs(list(niveis_inters.values())[j][est], {Number: ()}).expr) for j in (ind_col + i, ind_col + 1)]

                    linha, = eixos_energia.plot(coords_x_linha, coords_y_linha, color = self.cor_lin_trac, linestyle='--', linewidth = self.lar_lin_trac)
                    linha.set_dashes([self.tam_traço, self.esp_traço, 0, 0])
                
    def SetasVerticais(self, niveis_inters, eixos_energia):

        for ind_col, col in enumerate(niveis_inters.values()):

            x_lin = (self.min_x_diag + self.max_x_diag + (2*(ind_col + 1) - len(niveis_inters))*(self.lar_colunas + self.esp_colunas) - self.esp_colunas)/2

            for ind_nvl in range(len(col.keys())-1):

                med_niv_energ = self.expr.FiltrarArgs(sum(list(col.keys())[ind_nvl:ind_nvl+2])/2, {Number: ()}).expr
                dif_niv_energ = list(col.keys())[ind_nvl+1] - list(col.keys())[ind_nvl]
                eixos_energia.text(x_lin + self.mar_txt_dif, med_niv_energ, self.ExpressãoTeX(['', dif_niv_energ]), fontdict = dict(fontsize = self.tam_txt_dif, 
                                fontweight='bold', color = self.cor_txt_ket, family=self.font_txt), ha='left', va='center', bbox=dict(facecolor=self.cor_fd_dif, 
                                edgecolor=self.cor_bd_fd_ket, boxstyle=f'round,pad={self.tam_fd_txt}', alpha=self.tra_fd_dif))
                
                for i in range(2):

                    eixos_energia.arrow(x_lin, med_niv_energ, 0, (2*i-1)*float(self.expr.FiltrarArgs((1/2 - self.mar_seta)*dif_niv_energ, {Number: ()}).expr), length_includes_head=True, 
                                        head_width=(2/(3**1/2))*self.alt_ponta_seta, head_length=self.alt_ponta_seta, linewidth=self.lar_setas_vert, color=self.cor_seta)
    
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

        str_simb_func, func = expr

        match func:

            case Matrix():

                expr_latex = sp.latex(func)

                addictions = {
                    
                    0: f'${str_simb_func}=', 
                    'len': '$'
                }
                replacements = {

                    r'\begin{matrix}': f'\\begin{{matrix}}{{{self.base_acoplada.dim*"c"}}}',
                    'matrix': 'array',
                    **{simb.name: self.expr.simbols[simb.name][0] for elem in func for simb in elem.free_symbols}
                }

            case list():

                expr_latex = sp.latex(func)

                addictions = {
                    
                    0: f"\\begin{{eqnarray*}}",
                    'len': r"\end{eqnarray*}"
                }
                replacements = {

                    r'\left[': '',
                    r'\right]': ''
                }

            case Expr():

                expr_latex = str(func)

                addictions = {
                    
                    0: f"\\begin{{eqnarray*}}{str_simb_func}",
                    'len': r"\end{eqnarray*}"
                }
                replacements = {

                    'log': 'ln',
                    r'\cdot': '',
                    **{simb.name: (f'|J|' if self.expr.simbols[simb.name][0]=='J' and str_simb_func==' ' else self.expr.simbols[simb.name][0]) for simb in func.free_symbols}
                    #**{self.expr.simbols[simb.name] + '*': self.expr.simbols[simb.name] for simb in func.free_symbols}
                }

            case _:
                
                expr_latex = func

                addictions = {
                    
                    0: f"\\begin{{eqnarray*}}{str_simb_func}",
                    'len': r"\end{eqnarray*}"
                }
                replacements = {

                    'log': 'ln',
                    r'\cdot': '',
                    **{simb: self.expr.simbols[simb][0] for simb in self.expr.simbols.keys()}
                }

        for ind, string in addictions.items():

            if type(ind)==int:
                
                if ind: expr_latex = expr_latex[:ind] + string + expr_latex[ind+1:]
                else: expr_latex = string + expr_latex

            else: expr_latex = expr_latex + string

        for string1, string2 in replacements.items(): expr_latex = expr_latex.replace(string1, string2)

        return self.Separadores(expr_latex)

    def FigDiag(self, inds): #Essa função plota o diagrama de energias do sistema

        fig_diag = Figure(figsize=self.figsize_diag, dpi=self.dpi_diag)
        fig_diag.set_facecolor(self.cor_figuras)

        eixos_energia = fig_diag.add_subplot(111)
        eixos_energia.axis('off') #Desativando eixos
            
        fig_diag.subplots_adjust(left=self.mar_hori_diag, right=1-self.mar_hori_diag, top=1-self.mar_topo_diag, bottom=self.mar_base_diag)

        list_CombInters = list(chain(*[inters.keys() for inters in list(self.CombInters(inds[1]).nvlkey.values())]))

        self.min_energia = float(self.expr.FiltrarArgs(min(list_CombInters), {Number: ()}).expr) #Mínimo de energia
        self.max_energia = float(self.expr.FiltrarArgs(max(list_CombInters), {Number: ()}).expr) #Máximo de energia
        
        lar_lin_nvl = float((self.lar_lin_nivel*(self.max_energia - self.min_energia))/(72*eixos_energia.get_window_extent().transformed(fig_diag.dpi_scale_trans.inverted()).height)) #Largura das linhas de nível em unidades de energia
        
        eixos_energia.set_xlim(self.min_x_diag, self.max_x_diag) #Configurando limites para o eixo x
        eixos_energia.set_ylim(self.min_energia - lar_lin_nvl, self.max_energia + lar_lin_nvl) #Configurando limites para o eixo y
        eixos_energia.set_position([0, 0, 1, 1])
        
        self.LinhasNiveis(self.CombInters(inds[1]).nvlkey, eixos_energia)
        self.LinhasTracejadas(self.CombInters(inds[1]).estkey, eixos_energia)
        self.SetasVerticais(self.CombInters(inds[1]).nvlkey, eixos_energia)
        
        fig_diag.tight_layout()

        self.str_simbs =  [self.expr.simbols[simb.name] for simb in list_CombInters[-1].free_symbols]

        return fig_diag

    def FigExpr(self, inds):

        fig_expr = Figure(figsize=(6,6), dpi=100)
        fig_expr.set_facecolor(self.cor_figuras)

        eixos_expr = fig_expr.add_subplot(111)
        eixos_expr.axis('off') #Desativando eixos

        if inds==[0,0]:
 
            matriz_H =  sum(self.H_inters.values(), zeros(self.base_acoplada.dim))
            expr_tex_H = self.ExpressãoTeX(['H', matriz_H])
            eixos_expr.text(0.5, 0.5, expr_tex_H, fontsize=self.tam_texto_H, fontweight='bold', color = self.cor_texto_H, ha='center', 
                                    va='center', bbox=dict(facecolor=self.cor_fd_H, edgecolor=self.cor_bd_fd_H, boxstyle='round,pad=0.5', 
                                    alpha=self.transp_fd_H), transform=fig_expr.transFigure)
            
            self.str_simbs =  [self.expr.simbols[simb.name] for simb in matriz_H.free_symbols]
            
        else: 

            simb, expr_latex = self.sistema[0].Propriedades(inds[1]).exprlatex
            expr_tex = self.ExpressãoTeX((sp.latex(simb) + '=', expr_latex))   
            eixos_expr.text(0.5, 0.5, expr_tex, fontsize=self.tam_texto_expr, fontweight='bold', color = self.cor_texto_expr, ha='center', va='center', bbox=dict(facecolor=self.cor_fd_expr, 
                        edgecolor=self.cor_bd_fd_expr, boxstyle='round,pad=0.5', alpha=self.transp_fd_expr), transform=fig_expr.transFigure)

            self.str_simbs =  [self.expr.simbols[nome_simb] for nome_simb in self.expr.simbols.keys() if nome_simb in expr_latex]

        return fig_expr

    def FigGraf(self, ind): #Essa função plota os gráficos das quantidades magnéticas e termodinâmicas do sistema

        rcParams['text.usetex'] = True

        fig_graf = Figure(figsize=self.figsize_graf, dpi=self.dpi_graf)
        fig_graf.subplots_adjust(left=self.mar_hori_graf, right=1-self.mar_hori_graf, top=1-self.mar_topo_graf, bottom=self.mar_base_graf)
        fig_graf.set_facecolor(self.cor_figuras)

        eixos_graf = fig_graf.add_subplot(111)

        eixos_graf.spines['bottom'].set_color('white')
        eixos_graf.spines['top'].set_color('white') 
        eixos_graf.spines['right'].set_color('white')
        eixos_graf.spines['left'].set_color('white')

        eixos_graf.tick_params(axis='x', colors='white')
        eixos_graf.tick_params(axis='y', colors='white')

        fator_simb, func, var, expo = self.sistema[0].Propriedades(ind).func

        self.expo_tex, self.fator_simb_tex = self.ExpressãoTeX([' ', expo]), self.ExpressãoTeX([' ', fator_simb])

        eixos_graf.set_xlabel(self.expo_tex, color='white')
        eixos_graf.set_ylabel(self.fator_simb_tex, color='white')

        eixos_graf.set_facecolor(self.cor_fundo_graf)
        eixos_graf.patch.set_alpha(self.transp_fd_graf)

        lista_X = [x for x in np.arange(self.min_x_graf, self.max_x_graf, self.res_x_graf)]

        for i, sistema in enumerate(self.sistema):

            func, var = sistema.Propriedades(ind).func[1:-1]
            lista_F = [float(func.subs(var, val_x)) for val_x in lista_X]    
            eixos_graf.plot(lista_X, lista_F, color=self.cor_curva_graf[i+1-int(self.sistema[0].bool_sinal_J)], label=['J > 0', 'J < 0'][i])

            if len(self.sistema)>1: eixos_graf.legend()
            else: pass   

        eixos_graf.set_xlim(self.min_x_graf, self.max_x_graf)

        return fig_graf

    def FigToolTip(self, inds): #Essa função plota a tool_tip de rodapé do sistema

        plt.rcParams.update({

            'text.usetex': False,
            'font.family': self.font_tool_tip,
            'mathtext.fontset': 'dejavusans'  # Para combinar visualmente com Verdana
        })

        if inds[0]: 
            
            if inds[1]: tool_tip = "Gráfico de " + self.fator_simb_tex + " em função de " + self.expo_tex 
            else: tool_tip = '\n'.join([fr"$\mathbfit{{{simb}}}$: {desc}" for simb, desc in self.str_simbs])

        else: tool_tip = ""

        fig_tool_tip = Figure() # Cria uma figura temporária para medir o tamanho do texto
        canvas = FigureCanvas(fig_tool_tip) # Cria um canvas para renderizar a figura
        ax = fig_tool_tip.add_subplot(111) # Adiciona um eixo à figura
        ax.axis('off') # Desativa os eixos para não exibir nada
        text_tool_tip = ax.text(0, 0, tool_tip, fontsize=self.tam_tool_tip) # Adiciona o texto à figura
        canvas.draw() # Renderiza a figura para calcular o tamanho do texto
        bbox = text_tool_tip.get_window_extent(renderer=canvas.get_renderer()) #Criando caixa delimitadora do texto
        lar_pixels, alt_pixels = bbox.width, bbox.height #Largura e altura do texto em pixels
        plt.close(fig_tool_tip) #Fecha a figura temporária
        fig_size = (lar_pixels/self.dpi_tool_tip + 2*self.mar_box_tool_tip, alt_pixels/self.dpi_tool_tip + 2*self.mar_box_tool_tip) if tool_tip else (0, 0)
        fig_tool_tip = Figure(figsize=fig_size, dpi=self.dpi_tool_tip) #Cria uma nova figura com o tamanho do texto
        ax_tool_tip = fig_tool_tip.add_subplot(111) #Adiciona um eixo à nova figura
        ax_tool_tip.axis('off') #Desativa os eixos para não exibi-los
        ax_tool_tip.text(self.mar_box_tool_tip/(lar_pixels/self.dpi_tool_tip + 2*self.mar_box_tool_tip), 1 - self.mar_box_tool_tip/(alt_pixels/self.dpi_tool_tip + 2*self.mar_box_tool_tip), tool_tip, fontsize=self.tam_tool_tip, va='top', ha='left', transform=fig_tool_tip.transFigure) #Adiciona o texto à nova figura
  
        return fig_tool_tip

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
            
            ["Spin 1: ", "Spin 2: ", "a: ", "b: "], 
            ["J > 0: ", "J < 0: "]
        ]

        self.tool_tips_widgets = {

            Entry: [
                
                "Valor do spin 1",
                "Valor do spin 2",
                "Intensidade relativa da interação Zeeman",
                "Intensidade relativa da interação dipolar"
            ],

            Canvas: [
                
                "Voltar", 
                "Avançar"
            ]
        }

        self.font_tool_tip = 'verdana'
        self.tam_tool_tip = 8 #Tamanho do texto da tool_tip de rodapé
        self.delay_tool_tip = 600 #Tempo de exibição da tool_tip de rodapé em milissegundos

        self.msg_delay = [

            [['Gerando expressão'], ['Plotando diagrama']],
            [['Gerando expressão', 'Plotando gráfico']]
        ]

        self.fd_msg_delay = 'black'
        self.cor_msg_delay = 'white'
        self.font_msg_delay = 'verdana'
        self.tam_msg_delay = 10 #Tamanho do texto da tool_tip de rodapé

        self.mar_lbl_finput_y = 0.18 #margem das labels em relação à borda superior
        self.mar_ent_finput_y = 0.15 #margem das entradas em relação à borda superior

        self.lar_entradas = 0.03 #Largura das entradas
        self.alt_entradas = 0.7 #Altura das entradas

        self.font_labels = 'verdana' #Fonte das labels
        self.cor_labels = 'white' #Cor das labels
        self.tam_labels = 9 #Tamanho da fonte das labels

        self.relx_lbl_spin1 = 0.01 #Posição da primeira label (spin 1)

        self.relm_lbl_entr = 0.00 #margem das labels em relação à respectiva entrada
        self.mar_entr_lbl = 0.015 #margem entre a entrada e a label seguinte

        self.lar_bot_input = 0.08
        self.alt_bot_input = 0.7
        self.mar_bot_entr = 0.03
        self.mar_bots = 0.17

        self.lar_cvcb = 0.2 #Largura do canva do checkbox
        self.mar_cvcb_entr = 0.013 #margem do canva do checkbox em relação à última entrada
        self.rely_cvcb = 0.0153 #posição y do canva do checkbox
        self.mar_botao_cb = 0.05 #margem do botao em relação ao último checkbox

        self.diam_checkbox = 0.013 #diâmetro do checkbox
        self.mar_lbl_cb_bot = 0.03 #margem da primeira label J em relação a botão 1
        self.mar_cb_canva_y = 0.0058 #margem do checkbox em relação à borda superior do canva
        self.mar_cb_lbl = 0.0073 #margem do checkbox em relação à label seguinte
        self.mar_lbl_cb = 0 #margem das labels em relação aos respectivos checkboxes

        self.alt_setas = 0.011
        self.mar_setas = 0.175
        self.rely_tit_graf = -0.1
        self.rely_tit_diag = -0.1

        self.cor_lin_ext_setas = '#6c788c' #Cor da linha externa das setas
        self.lar_lin_ext_setas = 0.000732

        self.cor_setas = 'white'

        self.id_delay = None

    def Widgets(self):

        #Argumentos dos widgets

        self.frame_args = {

            'master': self.janela,
            'bd': round(self.borda_frame*self.alt_jan_pxls),
            'bg': self.cor_ctrle_frames,
            'highlightbackground': self.cor_borda_frames,
            'highlightthickness': round(self.larg_borda_frames*self.alt_jan_pxls)
        }

        label_args = {

            'bg': self.cor_ctrle_frames,
            'fg': self.cor_labels, 
            'font': (self.font_labels, self.tam_labels, 'bold')
        }

        canvas_args = {

            'bg': self.cor_ctrle_frames,
            'highlightthickness': 0
        }

        canva_setas_args = {

            'fill': self.cor_setas, 
            'outline': self.cor_lin_ext_setas, 
            'width': self.lar_lin_ext_setas
        }

        botao_args = {

            'bd': 3, 
            'bg': 'white', 
            'fg': 'black', 
            'font': ('verdana', 8, 'bold')
        }

        #Frames principais

        frame_input = Frame(**self.frame_args)
        self.frame_exprs = Frame(**self.frame_args)
        self.frame_plots = Frame(**self.frame_args)
        self.frame_tool_tip = Frame(master=self.janela, bg='white', width=0, height=0)
        self.label_tool_tip = Label(master=self.janela, text='', font=(self.font_tool_tip, self.tam_tool_tip))

        rely_frame_grafs = self.rely_frames + self.relh_frame_input + self.rely_frame_plot_input

        frame_input.place(relx = self.relx_frames, rely = self.rely_frames, relwidth = 1 - 2*self.relx_frames, relheight = self.relh_frame_input)
        self.frame_plots.place(relx = self.relx_frames, rely = rely_frame_grafs, relwidth = 1 - 2*self.relx_frames, relheight = 1 - rely_frame_grafs - self.rely_frames)

        self.coords_checkboxes = []
        soma_relw_lbl = 0
        
        for i in range(4):

            lbl_input = Label(frame_input, text=self.dados_input[0][i], **label_args)
            relw_lbl_input = lbl_input.winfo_reqwidth()/self.lar_jan_pxls
            relx_lbl_input = self.relx_lbl_spin1 + soma_relw_lbl + i*(self.relm_lbl_entr + self.lar_entradas + self.mar_entr_lbl)
            soma_relw_lbl = soma_relw_lbl + relw_lbl_input     
            lbl_input.place(relx = relx_lbl_input, rely = self.mar_lbl_finput_y)
            relx_input = relx_lbl_input + relw_lbl_input + self.relm_lbl_entr
            input = Entry(frame_input) #Criando input
            input.place(relx = relx_input, rely = self.mar_ent_finput_y, relwidth = self.lar_entradas, relheight = self.alt_entradas)
            input.bind("<Enter>", lambda event: self.ExibirToolTip(event, None)) #Exibindo tool_tip ao passar o mouse sobre o input
            input.bind("<Leave>", self.ApagarToolTip) #Apagando tool_tip ao retirar o mouse sobre o input
            input.id = i #Atribuindo o índice do input para identificar qual input recebeu o mouse
        
        lar_canva_cb = (1 - relx_input - self.lar_entradas)*(1 - 2*self.relx_frames)*self.lar_jan_pxls #Largura do canva do checkbox em pixels
        alt_canva_cb = (self.relh_frame_input - 2*(self.borda_frame + self.larg_borda_frames))*self.alt_jan_pxls #Altura do canva do checkbox em pixels
                            
        self.canva_checkbox = Canvas(frame_input, width = lar_canva_cb, height = alt_canva_cb, **canvas_args) #Criando canva

        for i in range(2):

            lbl_cb = Label(self.canva_checkbox, text=self.dados_input[1][i], **label_args) #Criando título para J>0
            lar_lbl_cb = lbl_cb.winfo_reqwidth() #Largura do titulo checkbox 1 em pixels

            relx_lbl_cb = (i*lar_lbl_cb + (i*(self.mar_lbl_cb + self.diam_checkbox + self.mar_cb_lbl))*self.lar_jan_pxls)/lar_canva_cb
                
            lbl_cb.place(relx = relx_lbl_cb, rely = 0.20) #Posicionando título do checkbox 1

            x_esq, y_esq = round(((i+1)*self.mar_lbl_cb + i*(self.mar_cb_lbl + self.diam_checkbox))*self.lar_jan_pxls) + (i+1)*lar_lbl_cb, round((alt_canva_cb - self.diam_checkbox*self.lar_jan_pxls)/2)
            x_dir, y_dir = x_esq + round(self.diam_checkbox*self.lar_jan_pxls), y_esq + round(self.diam_checkbox*self.lar_jan_pxls) #Coordenadas do ponto direito do checkbox 1 em pixels

            self.coords_checkboxes.append((x_esq, y_esq, x_dir, y_dir))
        
        self.canva_checkbox.bind("<Button-1>", lambda event: self.SelecionarCB(event, self.coords_checkboxes, self.val_logico_cb))

        #Botões do input

        self.relx_botao_1 = relx_input + self.lar_entradas + self.mar_bot_entr

        botao_1 = Button(frame_input, text='Calcular', **botao_args, command = lambda: self.Input()) #Criando botão
        botao_1.place(relx = self.relx_botao_1, rely = self.mar_lbl_finput_y, relwidth=self.lar_bot_input, relheight=self.alt_bot_input) #Posicionando botão
        botao_1.bind("<Enter>", lambda event: self.ExibirToolTip(event, None))
        botao_1.bind("<Leave>", lambda event: self.ExibirToolTip(event, None))
        
        self.botao_2 = Button(frame_input, text='Plotar', **botao_args, command = lambda: self.Exibir_Widgets(self.ind_selects)) #Criando botão

        #Canvas das setas

        lar_setas = ((3**1/2)/2)*self.alt_setas*self.lar_jan_pxls #Largura das setas em pixels
        alt_canva_setas = (self.alt_setas + 2*self.lar_lin_ext_setas)*self.lar_jan_pxls #Altura do canva das setas em pixels
        lar_canva_setas = 2*lar_setas + self.mar_setas*self.lar_jan_pxls #Largura do canva das setas em pixels
        relx_canva_bs = (1 - lar_canva_setas/self.lar_jan_pxls)/2 #Posição x relativa do canva na janela

        self.frames_select = []
        self.lbl_selects = []

        for i in range(3): 
            
            self.frames_select.append(Frame(**self.frame_args)) #Criando frames de seleção
            canva_setas = Canvas(self.frames_select[i], **canvas_args)
            canva_setas.place(relx = relx_canva_bs, rely = 0, width = lar_canva_setas, height = alt_canva_setas)  #Posicionando primeiro canva
            self.lbl_selects.append(Label(canva_setas, text = '', **label_args)) #Criando primeiro título

            for j in range(2):

                x1, y1 = j*lar_canva_setas, self.alt_setas*self.lar_jan_pxls/2 #Coordenadas do ponto central da seta em pixels
                x2, y2 = x1 - (2*j-1)*lar_setas, 0 #Coordenadas do ponto superior da seta em pixels
                x3, y3 = x1 - (2*j-1)*lar_setas, alt_canva_setas #Coordenadas do ponto inferior da seta em pixels
                seta = canva_setas.create_polygon([x1,y1,x2,y2,x3,y3], **canva_setas_args, tags=i)
                canva_setas.tag_bind(seta, '<ButtonPress-1>', self.PressionarSeta)
                canva_setas.tag_bind(seta, '<ButtonRelease-1>', self.SoltarSeta)
                canva_setas.tag_bind(seta, '<Enter>', lambda event: self.ExibirToolTip(event, None))
                canva_setas.tag_bind(seta, '<Leave>', self.ApagarToolTip)

        self.janela.mainloop()

    def ExibirToolTip(self, evento, fig_tool_tip):

        widget_alvo = evento.widget #input que recebeu o mouse

        match widget_alvo:

            case Entry():

                pos_input = widget_alvo.place_info() #capturando as coordenadas do input que recebeu o mouse
                id_widget = widget_alvo.id #capturando o id da seta pressionada
                pos_frame = widget_alvo.master.place_info() #capturando as coordenadas do frame que contém o input
                relx, rely = float(pos_input.get('relx'))*float(pos_frame.get('relwidth')) + self.relx_frames, float(pos_frame.get('rely')) + self.relh_frame_input
                anchor = 'nw'
                self.label_tool_tip.config(text=self.tool_tips_widgets[type(widget_alvo)][id_widget]) #Criando a tool_tip que será exibida ao passar o mouse sobre o input
                self.label_tool_tip.lift()
                self.tool_tip = self.label_tool_tip

            case Button():

                pos_frame = widget_alvo.master.place_info() #capturando as coordenadas do frame que contém o input
                id_widget = widget_alvo.id
                lar_fig, alt_fig, res_fig = fig_tool_tip.get_figwidth(), fig_tool_tip.get_figheight(), fig_tool_tip.dpi
                relh_frame = float(pos_frame.get('relheight'))
                mar_height = 0 if id_widget else relh_frame
                relx, rely = (0, 0) if (lar_fig, alt_fig)==(0, 0) else (float(pos_frame.get('relwidth'))/2 + self.relx_frames, float(pos_frame.get('rely')) + mar_height) #calculando a posição relativa do frame
                self.frame_tool_tip.config(width=lar_fig*res_fig, height=alt_fig*res_fig)
                canvas_tool_tip = FigureCanvasTkAgg(fig_tool_tip, master=self.frame_tool_tip)
                canvas_tool_tip.get_tk_widget().place(relx=0, rely=0, relwidth=1, relheight=1)
                self.tool_tip = self.frame_tool_tip 

            case _:

                anchor = 'n'

                if widget_alvo.winfo_children():

                    pos_input = widget_alvo.place_info() #capturando as coordenadas do input que recebeu o mouse
                    id_widget = widget_alvo.find_closest(evento.x, evento.y)[0]-1
                    pos_frame = widget_alvo.master.place_info() #capturando as coordenadas do frame que contém o input
                    relx = float(pos_input.get('relx'))*float(pos_frame.get('relwidth')) + self.relx_frames + id_widget*float(pos_input.get('width'))/self.lar_jan_pxls #calculando a posição relativa do canva
                    rely = float(pos_frame.get('rely')) + self.relh_frame_setas
                    self.label_tool_tip.config(text=self.tool_tips_widgets[type(widget_alvo)][id_widget])
                    self.label_tool_tip.lift()
                    self.tool_tip = self.label_tool_tip

                else:

                    pos_frame = widget_alvo.master.place_info() #capturando as coordenadas do frame que contém o input
                    id_widget = widget_alvo.id
                    lar_fig, alt_fig, res_fig = fig_tool_tip.get_figwidth(), fig_tool_tip.get_figheight(), fig_tool_tip.dpi
                    relh_frame = float(pos_frame.get('relheight'))
                    mar_height = 0 if id_widget else relh_frame
                    relx, rely = (0, 0) if (lar_fig, alt_fig)==(0, 0) else (float(pos_frame.get('relwidth'))/2 + self.relx_frames, float(pos_frame.get('rely')) + mar_height) #calculando a posição relativa do frame
                    self.frame_tool_tip.config(width=lar_fig*res_fig, height=alt_fig*res_fig)
                    canvas_tool_tip = FigureCanvasTkAgg(fig_tool_tip, master=self.frame_tool_tip)
                    canvas_tool_tip.get_tk_widget().place(relx=0, rely=0, relwidth=1, relheight=1)
                    self.tool_tip = self.frame_tool_tip            

        self.id_delay = self.janela.after(self.delay_tool_tip, lambda: self.tool_tip.place(relx=relx, rely=rely, anchor=anchor)) #Aguardando meio segundo para que a tool_tip apareça ao passar o mouse sobre o input

    def ApagarToolTip(self, evento):

        if self.id_delay is not None:

            self.janela.after_cancel(self.id_delay)
            self.id_delay = None

        self.tool_tip.place_forget() #removendo a tool_tip

    def SelecionarCB(self, evento, coords_checkboxes, val_logico_cb): #Essa função permite que a seleção do checkbox seja feita com o mouse

        self.val_logico_cb = val_logico_cb
        x, y = evento.x, evento.y #capturando as coordenadas do botão esquerdo do mouse ao ser pressionado

        for i, (x0, y0, x1, y1) in enumerate(coords_checkboxes): 

            if x0 <= x <= x1 and y0 <= y <= y1: #se as coordenadas do botão do mouse estiver sobre o checkbox e se o valor lógico dele for False

                if self.ind_selects[0]==1: 
                    
                    if self.val_logico_cb[i] and not self.val_logico_cb[i-1]: self.val_logico_cb[i] = True
                    else: self.val_logico_cb[i] = not self.val_logico_cb[i] #ele muda para True

                else:

                    if not self.val_logico_cb[i]:

                        self.val_logico_cb[i] = not self.val_logico_cb[i] #ele muda para True
                        self.val_logico_cb[i-1] = False #o outro checkbox muda para False

                    else: pass

                self.MarcarCB(coords_checkboxes, self.val_logico_cb) #e a marcação no interior do checkbox aparece

            else: pass #se o mouse não estiver sobre o checkbox, nada acontece

    def MarcarCB(self, coords_checkboxes, val_logico_cb): #Essa função cria a marcação no interior do checkbox quando ele é selecionado

        for i, (valor_logico, (x0, y0, x1, y1)) in enumerate(zip(val_logico_cb, coords_checkboxes)):

            self.canva_checkbox.create_oval(x0, y0, x1, y1, outline="black", width=2, fill="white") #Criando o círculo dos checkboxes

            if valor_logico: #se o valor lógico de um checkbox for TRUE,

                #as coordenadas do centro do círculo são calculadas

                centro_cb_x = (x0 + x1)/2 
                centro_cb_y = (y0 + y1)/2
                espaçamento = round(0.0047*self.lar_jan_pxls)

                self.canva_checkbox.create_oval(centro_cb_x - espaçamento, centro_cb_y - espaçamento, centro_cb_x + espaçamento, centro_cb_y + espaçamento, outline="black", width=0, fill="black", tags="circulo interno") #e o círculo interno é criado com uma marem especificada

            else: self.canva_checkbox.delete("circulo interno") #limpando o canva dos checkboxes

    def PressionarSeta(self, evento):
        
        if self.id_delay is not None:

            self.janela.after_cancel(self.id_delay)
            self.id_delay = None

        if self.id_animac: self.janela.after_cancel(self.id_animac)

        canva_setas = evento.widget #canva que contém a seta pressionada
        id_seta = canva_setas.find_closest(evento.x, evento.y)[0]
        canva_setas.itemconfig(id_seta, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        canva_setas.move(id_seta, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSeta(self, evento):

        canva_setas = evento.widget #canva que contém a seta pressionada
        id_seta = canva_setas.find_closest(evento.x, evento.y)[0] #capturando o id da seta pressionada
        id_canva_setas = int(canva_setas.gettags(id_seta)[0]) #capturando o id do canva que contém a seta pressionada
     
        self.ind_selects[id_canva_setas] = (self.ind_selects[id_canva_setas] + 2*id_seta - 3)%len(self.resultado.dados_plot[id_canva_setas][self.ind_selects[0] if id_canva_setas==1 else 0])
        self.ind_selects = [self.ind_selects[i] if i<=id_canva_setas else 0 for i in range(3)]
        
        canva_setas.itemconfig(id_seta, fill='white')  #Restaura a cor original
        canva_setas.move(id_seta, 0, -2)  #Move o triângulo de volta para cima
        
        self.Exibir_Widgets(self.ind_selects)

    def Exibir_Widgets(self, ind_selects):

        val_bools = [True, False] if self.val_logico_cb==[True, True] else [self.val_logico_cb[0]]
        self.sistema = [Sistema(conj_spins = [self.dados_inputs[0], self.dados_inputs[1]], bool_sinal_J = val_bool, int_inter_abs = [self.dados_inputs[2], self.dados_inputs[3]]) for val_bool in val_bools]
        self.resultado = Resultados(self.sistema)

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

        relx_canva_checkbox = self.relx_botao_1 + self.lar_bot_input + self.mar_lbl_cb_bot
        relx_botao_2 = self.relx_botao_1 + self.lar_bot_input + self.mar_bots

        if ind_selects[0]: 

            rely_frame_plots = rely_frame_exprs + self.relh_frame_exprs + self.rely_frame_plot_input

            for widget in self.frame_exprs.winfo_children() + self.frame_plots.winfo_children(): widget.destroy()

            frame_masters = [self.frame_exprs, self.frame_plots]

            self.frames_select[2].place_forget()
            self.canva_checkbox.place(relx = relx_canva_checkbox, rely = 0) #Posicionando o canva checkbox na janela
            self.botao_2.place(relx = relx_botao_2, rely = self.mar_lbl_finput_y, relwidth=self.lar_bot_input, relheight=self.alt_bot_input) #Posicionando botão 2

        else:

            self.val_logico_cb[1] = False if self.val_logico_cb == [True, True] else self.val_logico_cb[1]
            self.MarcarCB(self.coords_checkboxes, self.val_logico_cb)

            frame_masters = [self.frame_plots]

            if ind_selects[1]:

                self.canva_checkbox.place(relx = relx_canva_checkbox, rely = 0) #Posicionando o canva checkbox na janela
                self.botao_2.place(relx = relx_botao_2, rely = self.mar_lbl_finput_y, relwidth=self.lar_bot_input, relheight=self.alt_bot_input) #Posicionando botão 2

                if len(self.sistema[0].Hamiltoniano())>2:
                
                    rely_frame_plots = rely_frame_select_3 + self.relh_frame_setas + self.rely_frame_plot_input
                    
                    self.frames_select[2].place(relx = self.relx_frames, rely = rely_frame_select_3, relwidth = 1 - 2*self.relx_frames, relheight = self.relh_frame_setas)
                    self.lbl_selects[2].config(text = self.resultado.dados_plot[2][0][ind_selects[2]])
                    self.lbl_selects[2].place(relx = (1 - self.lbl_selects[2].winfo_reqwidth()/self.lbl_selects[2].master.winfo_width())/2, rely = self.rely_tit_graf)

                else:

                    rely_frame_plots = rely_frame_select_2 + self.relh_frame_setas + self.rely_frame_plot_input
                    self.frames_select[2].place_forget()

            else:

                rely_frame_plots = rely_frame_select_2 + self.relh_frame_setas + self.rely_frame_plot_input

                self.frames_select[2].place_forget()
                self.canva_checkbox.place_forget()
                self.botao_2.place_forget()

        self.frame_plots.place(relx = self.relx_frames, rely = rely_frame_plots, relwidth = 1 - 2*self.relx_frames, relheight = 1 - rely_frame_plots - self.rely_frames)

        self.DelayAnimac(frame_masters, ind_selects, 0, [])

        threading.Thread(target = lambda: self.GerarDados(frame_masters, ind_selects), daemon=True).start()

    def DelayAnimac(self, frame_masters, ind_selects, num_pontos, lista_lars_lbl):

        if num_pontos==0: lista_lars_lbl = []

        for i, frame in enumerate(frame_masters):
            
            for widget in frame.winfo_children(): widget.destroy()
            msg_delay = self.msg_delay[ind_selects[0]][0 if ind_selects[0] else ind_selects[1]][i] + num_pontos*'.'
            label_delay = Label(master=frame, bg=self.fd_msg_delay, fg=self.cor_msg_delay, text=msg_delay, font=(self.font_msg_delay, self.tam_msg_delay))
            
            if num_pontos==0: 
                
                lar_lbl_tool_tip_in, alt_lbl_tool_tip_in = label_delay.winfo_reqwidth(), label_delay.winfo_reqheight()
                lista_lars_lbl.append((lar_lbl_tool_tip_in, alt_lbl_tool_tip_in))
                
            else: lar_lbl_tool_tip_in, alt_lbl_tool_tip_in = lista_lars_lbl[i]

            label_delay.place(relx = 0.5 - lar_lbl_tool_tip_in/(2*frame.winfo_width()), rely = 0.5 - alt_lbl_tool_tip_in/(2*frame.winfo_height()))

        num_pontos = (num_pontos + 1)%4

        self.id_animac = self.janela.after(500, lambda: self.DelayAnimac(frame_masters, ind_selects, num_pontos, lista_lars_lbl))

    def GerarDados(self, masters, ind):

        if ind[0]: dados_gerados = [(self.resultado.FigExpr(ind[0:2]), self.resultado.FigToolTip([ind[0], 0]), masters[0]), (self.resultado.FigGraf(ind[1]), self.resultado.FigToolTip([ind[0], 1]), masters[1])]
        else: dados_gerados = [(self.resultado.FigExpr(ind[0:2]), self.resultado.FigToolTip(ind[0:2]), masters[0])] if ind==[0, 0, 0] else [(self.resultado.FigDiag(ind[1:]), self.resultado.FigToolTip(ind[0:2]), masters[0])]

        self.janela.after(0, lambda: self.ExibirDados(dados_gerados))

    def ExibirDados(self, dados):

        if self.id_animac: self.janela.after_cancel(self.id_animac)

        for id, dado in enumerate(dados):

            fig_dado, fig_tool_tip, master = dado
            for widget in master.winfo_children(): widget.destroy()
            fig_canvas = FigureCanvasTkAgg(fig_dado, master=master)
            canvas = fig_canvas.get_tk_widget()
            canvas.place(relx=0, rely=0, relwidth=1, relheight=1)
            canvas.bind("<Enter>", lambda event, fig=fig_tool_tip: self.ExibirToolTip(event, fig)) #Exibindo tool_tip ao passar o mouse sobre o frame das expressões
            canvas.bind("<Leave>", self.ApagarToolTip) #Apagando tool_tip ao retirar o mouse sobre o frame das expressões
            canvas.id = id #Atribuindo um id para o canvas

    def Input(self):

        #Dados de entrada (input)

        try:

            #dados_inputs = [Rational(input.get()) for input in inputs]

            self.dados_inputs = [Rational('1/2'), Rational('1/2'), Rational('1/2'), Rational('0')]

            condicoes = [

                4*float(self.dados_inputs[0])%2==0,
                4*float(self.dados_inputs[1])%2==0,
                0<float(self.dados_inputs[0])<=1,
                0<float(self.dados_inputs[1])<=1,
                self.dados_inputs[2]>=0,
                self.dados_inputs[3]>=0
            ]
            
            if not all(condicoes): raise ValueError("Os spins devem ser inteiros ou semi-inteiros positivos e menores ou iguais a 1 e as constantes de interação devem ser não negativas!")
            else:

                self.val_logico_cb = [True, False]
                self.ind_selects = [0, 0, 0]
                self.MarcarCB(self.coords_checkboxes, self.val_logico_cb)         
                self.Exibir_Widgets(self.ind_selects)
         
        except ValueError as ve: messagebox.showerror("Erro", f"Valor(es) incorreto(s).\nDetalhes do erro: {ve}")

interface = Interface('USUARIO').Widgets()