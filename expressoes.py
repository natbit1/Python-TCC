import sympy as sp
from sympy import Rational, Number, Symbol, Mul, Add, Pow, Expr, exp, log, Function, E, S, Basic, Max, factor_terms, expand, gcd, fraction
from collections import namedtuple
from sympy.core.operations import AssocOp
from types import NoneType
from itertools import chain

class Expressoes:

    def __init__(self):

        self.simbols = { #LISTA DE SÍMBOLOS MATEMÁTICOS USADOS NAS EXPRESSÕES SYMPY
            
            r'S_{A}': ['U', 'Energia interna'], #Energia interna (0)
            r'S_{B}': ['S', 'Entropia'], #Entropia (1)
            r'S_{C}': ['F', 'Energia livre de Helmholtz'], #Energia livre de Helmholtz (2)
            r'S_{D}': ['c', 'Calor específico'], #Calor específico (3)
            r'S_{E}': ['M', 'Magnetização'], #Magnetização (4)
            r'S_{F}': [r'\chi ', 'Susceptibilidade magnética'], #Susceptibilidade magnética (5)
            r'S_{H}': ['N', 'Número de dímeros'], #Número de dímeros (6)
            r'S_{G}': [r'\mu_{0}', 'Momento magnético de spin'], #Momento magnético de spin (7)
            r'S_{I}': ['g', 'Constante giromagnética'], #Constante giromagnética (8)
            r'S_{J}': [r'\mu_{B}', 'Momento do campo magnético'], #Momento do campo magnético (9)
            r'S_{K}': [r'k_{B}', 'Constante de Boltzmann'], #Constante de Boltzmann (10)
            r'S_{L}': ['J', 'Constante de troca'], #Constante de troca (11)
            r'S_{M}': ['T', 'Temperatura'], #Temperatura (12)
            r'S_{N}': [r'\beta ', 'Fator beta'], #Fator β = 1/(k_{B}*T) (13)
            r'S_{O}': ['x', 'Variável de substituição'], #x = k_{B}*T/J (14)
            r'S_{P}': ['Z', 'Função de partição'] #Função de partição (15)    
        }

    #ESSE MÉTODO CRIA OBJETOS SYMBOL A PARTIR DE UMA STRING E DE PROPRIEDADES MATEMÁTICAS

    def CriarSimb(self, simb):

        ind_simb, props_simb = simb #Separando o nome do símbolo e suas propriedades
        simb = Symbol(list(self.simbols)[ind_simb], **props_simb)

        return simb

    #ESSE MÉTODO FILTRA UMA EXPRESSÃO SYMPY COM BASE NAS CARACTERÍSTICAS DOS ARGUMENTOS COMO O VALOR, O NOME, O TIPO E ETC.

    def FiltrarArgs(self, expr, filts_args_pows, tipo_filtro):

        dic_const_args, dic_var_args, dic_inc_args = {}, {}, {} #Inicializando dicionários de argumentos constantes, variáveis e incertos
        args_filtrados, exprs_montadas = {}, {} #Inicializando dicionários de argumentos filtrados e expressões montadas

        if not isinstance(expr, Number): expr = S(expr) #Se a expressão não for uma instância de Number como int ou float, ela é convertida para um objeto Number
    
        val_bool = issubclass(expr.func, AssocOp) #Se a expressão for comutativa guardamos True, caso contrário guardamos False

        #Se a expressão for comutativa, mas o tipo diferente do filtro ou se não for comutativa ela é convertida para o tipo do filtro

        if (val_bool and expr.func!=tipo_filtro) or not val_bool: expr = tipo_filtro(*[expr, tipo_filtro.identity], evaluate=False)

        for arg in expr.args:

            if arg==tipo_filtro.identity: continue #Se o argumento for igual ao elemento identidade da operação, passamos o loop
            else: partes_arg_int = list(arg.as_base_exp()) #Caso contrário, extraimos a base e o expoente do argumento

            args_filtrados[arg] = partes_arg_int #Guardando as partes do argumento no dicionário

            for i, filt_args_pows in enumerate(filts_args_pows.items()):

                partes_encontradas = [] #Inicializando lista de subargumentos

                for j, filt_part_arg in enumerate(filt_args_pows):

                    part_arg = partes_arg_int[j] #Parte do argumento (base ou expoente)

                    #Características da parte do argumento

                    args_part_arg = {
                                        'arg': part_arg, #Parte do argumento
                                        'type': type(part_arg) #Tipo construtor do argumento (Integer, Rational, Float e etc.)
                                    } | (
                                            { #Se o tipo do argumento (Integer, Float e etc.) for uma instância de Number, 
                                                #as seguintes strings passadas ao filtro de argumentos serão avaliadas:
                                                
                                                "integer": part_arg.is_integer, #O valor é True se o argumento for inteiro, caso contrário é False
                                                "rational": part_arg.is_rational, #O valor é True se o argumento for racional, caso contrário é False 
                                                "irrational": part_arg.is_irrational, #O valor é True se o argumento for irracional, caso contrário é False
                                                "real": part_arg.is_real, #O valor é True se o argumento for real, caso contrário é False
                                                "complex": part_arg.is_complex, #O valor é True se o argumento for complexo, caso contrário é False
                                                "positive": part_arg.is_positive, #O valor é True se o argumento for positivo, caso contrário é False
                                                "negative": part_arg.is_negative, #O valor é True se o argumento for negative, caso contrário é False
                                                "zero": part_arg.is_zero, #O valor é True se o argumento for nulo, caso contrário é False
                                                "finite": part_arg.is_finite, #O valor é True se o argumento for finito, caso contrário é False
                                                "infinite": part_arg.is_infinite, #O valor é True se o argumento for infinito, caso contrário é False
                                                
                                            } if isinstance(part_arg, Number) 
                                                else (
                                                        #Caso o argumento for instância de Symbol, o nome do símbolo e as strings fornecidas por assumptions0 serão avaliadas:

                                                        {'name': part_arg.name} #Nome do símbolo
                                                        | part_arg.assumptions0 #Dicionário de strings contendo as strings de Symbol. 
                                                                                #Ele possui a string de Number e mais algumas outras como "non_positive", "non_negative", "commutative" e etc.
                                                    )
                                                if isinstance(part_arg, Symbol) 
                                                else {} #Caso o argumento não for um Number e nem um Symbol não há qualquer string a ser avaliada.
                                        )
                    
                    #O filtro de argumentos é formatado para uma tupla de tuplas

                    filt_part_arg = filt_part_arg if type(filt_part_arg) in [tuple, frozenset] and not any(type(val) in [bool, NoneType] for val in filt_part_arg) else ((filt_part_arg,),)
                    filt_part_arg = type(filt_part_arg)(
                                                            filt if type(filt)==tuple and not any(type(val) in [bool, NoneType] for val in filt) else (filt,)
                                                            for filt in filt_part_arg
                                                        )

                    #Se houver filtro, mas se não houver correspondência entre o argumento e o filtro passado

                    if filt_part_arg and not any(
                                                    all(
                                                            filt in args_part_arg.values() if filt in self.simbols or isinstance(S(filt), Expr)
                                                                                        else ( 
                                                                                            
                                                                                            filt[0] not in args_part_arg if filt[1]==None
                                                                                            else filt in args_part_arg.items()
                                                                                        )
                                                                                        if type(filt)==tuple
                                                                                        else filt in args_part_arg['type'].mro()
                                                            for filt in filts
                                                        ) 
                                                    for filts in filt_part_arg
                                                ): 
                    
                        if type(filt_part_arg)==tuple: continue #O argumento é ignorado caso o filtro for uma tupla
                        else: partes_encontradas.append(part_arg) #O argumento é guardado caso o filtro for um frozenset

                    #Caso contrário, se não houver filtro ou se houver correspondência entre o argumento e o filtro passado

                    else: 
                    
                        if type(filt_part_arg)==tuple: partes_encontradas.append(part_arg) #O argumento é guardado caso o filtro for uma tupla
                        else: continue #O argumento é ignorado caso o filtro for um frozenset

                if len(partes_encontradas)==2: break #Se a base e expoente forem encontrados o loop é encerrado       
                else: #Caso contrário, 
                    
                    if i==len(filts_args_pows)-1: args_filtrados.pop(arg) #Se a base e expoente não forem encontrados, o argumento é excluido do dicionário
                    else: pass

        for arg_filt, partes in args_filtrados.items():
            
            base, expo = partes #Base e expoente

            #adicionando provisoriamente o argumento ao dicionário de constantes

            if base in dic_const_args: dic_const_args[base].append(expo) #Se a base já tiver no dicionário apenas o expoente é guardado
            else: dic_const_args[base] = [expo] #Caso contrário a base e o expoente são adicionados

            if isinstance(arg_filt, Number): pass #Se o argumento for um Number, continua no dicionário
            else: #Se não for um Number, os símbolos do argumento são avaliados
            
                bool_const = [simb.assumptions0.get("constant") for simb in arg_filt.free_symbols] #Lista de símbolos definidos "constant"==True

                if None in bool_const: #Se houver algum símbolo sem "constant" definido, 
                    
                    dic_const_args.pop(base) #o argumento é excluido do dicionário de constantes e adicionado ao dicionários de incertos
                    
                    if base in dic_inc_args: dic_inc_args[base].append(expo) #Se a base já tiver no dicionário apenas o expoente é guardado
                    else: dic_inc_args[base] = [expo] #Caso contrário a base e o expoente são adicionados
                    
                    continue

                else: #Se todos os símbolos tiverem "constant" definido

                    if any(not bool for bool in bool_const): #e se o argumento tiver algum símbolo com "constant"=False,  
    
                        dic_const_args.pop(base) #ele é removido do dicionário de constantes e adicionado ao dicionário de variáveis

                        if base in dic_var_args: dic_var_args[base].append(expo) #Se a base já tiver no dicionário apenas o expoente é guardado
                        else: dic_var_args[base] = [expo] #Caso contrário a base e o expoente são adicionados

                    else: pass

        for i, (nome, dic) in enumerate(zip(['const', 'func', 'inc'], [dic_const_args, dic_var_args, dic_inc_args])):
        
            if dic: #Se houver elementos no dicionário de argumentos

                args_pow = sum([[Pow(base, expo, evaluate=(expo==1 or base==E)) for expo in expos] for base, expos in dic.items()], []) #Obtemos a lista dos argumentos filtrados
                
                if isinstance(expr, Function) and type(expr)!=exp: expr_montada = args_pow[0] #Se expr for uma instância de Function como exp, log e etc., a expressão montada será o argumento único da tupla
                else: expr_montada = expr.func(*args_pow, evaluate=set(args_pow) & set(expr.args)!=set(args_pow)) #Caso contrário será a expressão remontada com os argumentos filtrados

            else: expr_montada = expr.func.identity if val_bool else None #Se não houver elementos, a expressão montada será o elemento neutro da operação 
                                                                                                #(se a operação for Add ou Mul), caso contrário será None

            exprs_montadas = dict(sorted((exprs_montadas | {nome: expr_montada}).items(), key=lambda e: expr.args.index(e[1]) if e[1] in expr.args else -1))
    
        exprs = [expr for expr in exprs_montadas.values() if expr!=None] #Lista de expressões
        expr_filtr = expr.func(*exprs, evaluate=tuple(exprs)!=expr.args or 1 in exprs) #Expressão filtrada
        dict_expr = dict(sorted((dic_const_args | dic_var_args | dic_inc_args).items(), 
                                key=lambda arg: expr.args.index(Pow(arg[0], arg[1][0])) if arg in expr.args else -1)) #Dicionário da expressão filtrada com os argumentos separados em bases e expoentes

        result_formato = namedtuple("formato", ["expr", "const", "func", "dict"]) #Criando uma instância de namedtuple

        return result_formato(expr = expr_filtr, #Expressão filtrada 
                              const = exprs_montadas['const'], #Parte constante da expressão filtrada
                              func = exprs_montadas['func'], #Parte variável da expressão filtrada
                              dict = dict_expr) #Dicionário da expressão filtrada contendo as bases e expoentes dos argumentos

    #ESSE MÉTODO FORMATA UMA EXPRESSÃO SYMPY DE MANEIRA CONVENIENTE MAPEANDO OS ARGUMENTOS DA EXPRESSÃO DE DENTRO PARA FORA

    def FormatExpr(self, arg, var, expr=0, varrer=False):
 
        if not varrer: expr = arg
        
        if not isinstance(arg, Basic) or not arg.args: arg_alt = self.Alteracoes(expr, arg)
        else:

            varrer = True
            novos_args = [self.FormatExpr(arg_int, var, expr, varrer).sympy for arg_int in arg.args]
            arg_alt = self.Alteracoes(expr, arg.func(*[var if arg_int.is_Symbol and self.FiltrarArgs(arg_int, {((('constant', False), ('positive', True)),): ()}, Mul).dict
                                                     else arg_int for arg_int in novos_args]))
        
        arg_sympy, arg_latex = arg_alt.sympy, arg_alt.latex

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)

    def Alteracoes(self, expr, arg):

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

                if self.FiltrarArgs(arg, {Add: Number}, Mul).dict:

                    soma_fat = self.FatorarSoma(Add(*[arg_soma*Mul(*arg.args[:-1]) for arg_soma in arg.args[-1].args]), False)              
                    arg_sympy, arg_latex = soma_fat.sympy, soma_fat.latex[0]

                else: 
                    
                    if arg.has(Add): 
                        
                        arg_agrup = self.AgruparPotencias(arg)
                        arg_sympy, arg_latex = arg_agrup.sympy, arg_agrup.latex

                    else: arg_sympy, arg_latex = arg, sp.latex(arg)

        else: 
            
            if not isinstance(arg, Basic) or not arg.args: arg_sympy = Mul(1, arg, evaluate=False) if expr==arg else arg
            else: arg_sympy = arg
            
            arg_latex = sp.latex(arg)

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)

    def AgruparPotencias(self, arg):

        arg = Mul(*arg.args) if arg.is_Mul else arg
        expr_simb_pow = self.FiltrarArgs(arg, {Symbol: ()}, Mul)
        expr_num = Rational(self.FiltrarArgs(arg, {Number: ()}, Mul).expr)
        expr_func = arg/(expr_simb_pow.expr*expr_num)
        args_pow_arg = {}
        args_const_pot, reversed = {}, False

        for base, expos in list(expr_simb_pow.dict.items()):

            for expo in expos:

                if (self.FiltrarArgs(expr_simb_pow.expr, {r'S_{F}': ()}, Mul).dict and
                    'constant' in base.assumptions0 and base.assumptions0['constant'] and 
                    abs(expo)==1): 
                    
                    if expo in args_const_pot: args_const_pot[expo] = args_const_pot[expo]*base
                    else: 
                        
                        if expo<0: args_const_pot = {expo: base} | args_const_pot
                        else: args_const_pot = args_const_pot | {expo: base}

                    del expr_simb_pow.dict[base]
                    continue

                else:

                    if expo in args_pow_arg: args_pow_arg[expo] = args_pow_arg[expo]*base
                    else:
                        
                        if -expo in args_pow_arg:
                            
                            if expo>0: args_pow_arg[expo] = base/args_pow_arg.pop(-expo)
                            else: args_pow_arg[-expo] = args_pow_arg[-expo]/base

                        else: args_pow_arg[expo] = base
        
        if self.SepararFracao(expr_func)[0].is_Add and expr_num.is_Rational and not expr_num.is_Integer:
                    
            arg_func = expr_func

            if 1 in args_pow_arg and self.FiltrarArgs(args_pow_arg[1], {Symbol: ('negative', True)}, Mul).dict: 
                arg_num_sympy, arg_num_latex, args_pow_arg[1] = 1, '', args_pow_arg[1]*expr_num
            else: arg_num_sympy, arg_num_latex = expr_num, sp.latex(expr_num)
            
            args_pow_1 = [Pow(args_pow_arg[expo], expo, evaluate=expo==1) for expo in args_pow_arg]

        else:

            arg_func, sinal_num = (expr_func, expr_num) if expr_func.is_Add else (abs(expr_num)*expr_func, abs(expr_num)/expr_num)
            arg_num_sympy, arg_num_latex = 1, ''

            if 1 in args_pow_arg: args_pow_1 = [Pow(args_pow_arg[expo]*sinal_num if expo==1 else args_pow_arg[expo], expo, evaluate=expo==1) for expo in args_pow_arg]
            else: args_pow_1 = (sinal_num!=1)*[sinal_num] + [Pow(args_pow_arg[expo], expo, evaluate=expo==1) for expo in args_pow_arg]

            if arg_func.is_Rational and arg_func!=1: 

                args_pow_1.insert(0, arg_func)
                arg_func = S(1)

            for i, arg_pow in enumerate(args_pow_1):

                if not self.FiltrarArgs(arg_pow, {r'S_{F}': ()}, Mul).dict:

                    for expo, base in args_const_pot.items():

                        arg_pow_base, arg_pow_exp = (arg_pow.base, arg_pow.exp) if isinstance(arg_pow, Pow) else (arg_pow, 1)
                    
                        if expo>0: args_pow_1[i] = Pow(Mul(args_pow_1[i], base**(-expo), evaluate=False), -1, evaluate=False)
                        else: args_pow_1[i] = Mul(Pow(arg_pow_base, -arg_pow_exp, evaluate=False), base**(-expo), evaluate=False)  

                    break

        expo = self.FiltrarArgs(list(arg.find(exp))[0].exp if arg.has(exp) else 1, {Symbol: Number}, Mul)
        arg_var = list(self.FiltrarArgs(expr_simb_pow.expr, {('constant', False): ()}, Mul).dict.items())
        expo_pot = Pow(expo.expr, -arg_var[0][1][0], evaluate=expo.expr==1 or arg_var[0][1][0]==-1) if arg_var else S(1)

        args_pow_2 = []
        mul_args = 1

        for arg_pow in args_pow_1:

            arg_mod = arg_pow.func(*arg_pow.args) if arg_pow.args else arg_pow

            if self.FiltrarArgs(arg_mod, {symbol: () for symbol in expo.dict}, Mul).dict and expo.expr!=1: mul_args = mul_args*arg_mod
            else: args_pow_2.append(arg_pow)

        arg_comb = mul_args/expo_pot
        args_pow_2 = args_pow_2 + (arg_comb!=1)*[arg_comb]

        fator_J = self.FiltrarArgs(Mul(*args_pow_2), {r'S_{L}': (1, -1)}, Mul).expr
        sinal_fator = abs(fator_J)/fator_J
        prod_sympy = sinal_fator*arg_num_sympy*arg_func
        args_mul_1, args_mul_2 = Mul(*args_pow_1, evaluate=False), Mul(*args_pow_2, evaluate=False)
        
        mul_pow_sympy = Mul(args_mul_2, sinal_fator, evaluate=abs(args_mul_2)==1 or abs(sinal_fator)==1) 
        mul_pow_latex = (arg_num_latex + (abs(args_mul_1)!=1)*sp.latex(args_mul_1)).replace(r'\frac', r'\dfrac')

        arg_func_sympy = Mul(expo_pot, prod_sympy, evaluate=expo_pot==1 or abs(prod_sympy)==1)
        arg_func_latex = (arg_func!=1)*sp.latex(arg_func)

        somas = sorted(list(arg_func.find(Add)), key=lambda soma: not self.FatorarSoma(soma, False).latex[1])

        #Esse loop ordena os termos das somas de maneira conveniente

        for soma in somas:

            soma_latex, reversed = self.FatorarSoma(soma, reversed).latex
            arg_func_latex = arg_func_latex.replace(sp.latex(soma), soma_latex)

        arg_sympy, arg_latex = Mul(mul_pow_sympy, arg_func_sympy, evaluate=abs(mul_pow_sympy)==1 or abs(arg_func_sympy)==1), mul_pow_latex + arg_func_latex

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)

    def CombinarLog(self, arg):

        args_log = {}
        arg_sem_log_tot, arg_com_log_tot = 0, 0

        for arg_int in arg.args:

            if arg_int.has(log):

                key = self.FiltrarArgs(arg_int, {frozenset((log,)): ()}, Mul).expr
                val = self.FiltrarArgs(arg_int, {log: 1}, Mul).expr.args[0]

                if key in args_log: args_log[key].append(val)
                else: args_log[key] = [val]

            else: arg_sem_log_tot = arg_sem_log_tot + arg_int

        for (mult, logas) in args_log.items():

            mul_log = Mul(*logas, evaluate = False)

            if len(set(chain.from_iterable(args_log.values())))==1: arg_com_log_tot = arg - arg_sem_log_tot
            else:

                arg_com_log = mult*log(mul_log)

                if len(args_log) == 1: arg_com_log_tot = arg_com_log
                else: arg_com_log_tot = arg_com_log_tot + arg_com_log
                                
        arg_mod = arg_com_log_tot + arg_sem_log_tot

        return arg_mod

    def FatorarSoma(self, arg, reverse): #ESSA FUNÇÃO EXTRAI O FATOR COMUM DE UMA SOMA DE EXPONENCIAIS
            
        if isinstance(arg, Add):

            if not arg.has(log) and not arg.find(lambda arg_int: arg_int.is_Pow and arg_int.base.is_Add and arg_int.exp<0):

                lista_exps = sum([self.FiltrarArgs(arg_soma, {}, Mul).dict[E] if arg_soma.has(exp) else [0] for arg_soma in arg.args], []) #Lista de argumentos exponenciais
                max_exp = Max(*lista_exps) #Maior expoente da soma
                fator_exp = 1 if max_exp<=0 else exp(max_exp) #Fator exponencial
                arg_fat = factor_terms(arg, clear=True)
                fator_comum = self.FiltrarArgs(Mul(arg_fat, 1, evaluate=arg!=arg_fat), {frozenset((Add, E)): ()}, Mul).expr
                razao_exps_ord = sorted([arg_soma/(fator_comum*fator_exp) for arg_soma in arg.args], key=lambda p: list(p.find(exp))[0].exp if p.has(exp) else 0)
                razao_exps_sympy, reverter_sinal = (list(reversed(razao_exps_ord)), True) if self.FiltrarArgs(razao_exps_ord[0], {Number: Number}, Mul).expr<0 else (
                                                    list(reversed(razao_exps_ord)), False) if reverse else (razao_exps_ord, False)
                razao_exps_latex = [sp.latex(exp_sympy) for exp_sympy in razao_exps_sympy]
                fator_comum_sympy = fator_comum*fator_exp
                func_sympy, func_latex = Add(*razao_exps_sympy), ' + '.join(razao_exps_latex).replace('+ -', '-') 
                arg_sympy = Mul(fator_comum_sympy, func_sympy, evaluate=fator_comum_sympy==1)
                arg_latex = (sp.latex(arg_sympy).replace(sp.latex(func_sympy), func_latex), reverter_sinal)
                
            else:

                arg = self.CombinarLog(arg)
                fator_comum = self.FatorComum(arg.args)
                args_soma_sympy, args_soma_latex = [], []

                for i, arg_soma in enumerate(arg.args):

                    arg_soma_novo = self.AgruparPotencias(arg_soma/fator_comum)
                    arg_soma_sympy, arg_soma_latex = arg_soma_novo.sympy, arg_soma_novo.latex
                    num_arg = self.FiltrarArgs(arg_soma_sympy.func(*arg_soma_sympy.args) if arg_soma_sympy.args else arg_soma_sympy, {Number: ()}, Mul).expr
                    if i==0: num_arg_0 = num_arg
 
                    if num_arg<0: ind = len(args_soma_sympy)
                    else: 
                        
                        if arg_soma_sympy.has(log): ind = 0 if args_soma_sympy and num_arg_0<0 else len(args_soma_sympy) 
                        else: ind = 0

                    args_soma_latex.insert(ind, arg_soma_latex)
                    args_soma_sympy.insert(ind, arg_soma_sympy)

                fator_soma = self.FatorComum(args_soma_sympy)
                fator_sympy, fator_latex = fator_soma*fator_comum, sp.latex(fator_comum) if abs(fator_comum)!=1 else (1-fator_comum)/2*'-'

                fator_J = self.FiltrarArgs(fator_sympy, {r'S_{L}': (1, -1)}, Mul).expr
                sinal_fator = abs(fator_J)/fator_J

                fator_sympy = sinal_fator*fator_sympy

                soma_sympy, soma_latex = Add(*[self.AgruparPotencias(sinal_fator*arg_soma/fator_soma).sympy for arg_soma in args_soma_sympy]), ' + '.join(args_soma_latex).replace('+ -', '-').join([r'\left(', r'\right)'])
                arg_sympy, arg_latex = Mul(fator_sympy, soma_sympy, evaluate=fator_sympy==1), (fator_latex + soma_latex, True)
                
        elif isinstance(arg, Mul): 

            args_simb = self.FiltrarArgs(arg, {(Number, Symbol): Number}, Mul).expr
            arg_func = arg/args_simb
            arg_sympy = Mul(args_simb, arg_func, evaluate=args_simb==1 or arg_func==1)
            arg_latex = (sp.latex(arg_sympy), False)

        else: arg_sympy, arg_latex = arg, (sp.latex(arg), False)

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)
  
    def FatorarFracao(self, arg):
        
        if isinstance(arg, Mul) and self.FiltrarArgs(arg, {Add: ('negative', True)}, Mul).dict and not arg.args[-1].find(lambda arg_int: arg_int.is_Pow and arg_int.base.is_Add and arg_int.exp.is_negative):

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

            arg_number = self.FiltrarArgs(arg, {Number: Number}, Mul).expr
            num_arg_number, den_arg_number = fraction(arg_number)
            arg_func_num = self.FiltrarArgs(arg, {(E,): (), frozenset((Number,)): ('positive', True)}, Mul).dict
            arg_func_den = self.FiltrarArgs(arg, {frozenset((E,)): ('negative', True)}, Mul).dict
            args_func_num = dict((num_arg_number!=1)*[(num_arg_number, [1])]) | arg_func_num
            args_func_den = dict((den_arg_number!=1)*[(den_arg_number, [-1])]) | arg_func_den
            num = Mul(*sum([[base**expo for expo in expos] for (base, expos) in args_func_num.items()], []), evaluate=False)
            den = Mul(*sum([[base**(-expo) for expo in expos] for (base, expos) in args_func_den.items()], []), evaluate=False)

            return (num, den)

        else: return (arg, 1) 
     
    def SomarFracao(self, arg):

        partes_args = {}
        
        for arg_add in arg.args:

            num_arg, den_arg = self.SepararFracao(arg_add)

            if den_arg in partes_args: partes_args[den_arg] = partes_args[den_arg] + num_arg
            else: partes_args[den_arg] = num_arg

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
            num = self.FiltrarArgs(soma_fat.sympy.args[0], {Number: ()}, Mul).expr
            fator_J = self.FiltrarArgs(soma_fat.sympy.args[0], {r'S_{L}': ()}, Mul)
            arg_sympy = Mul(soma_fat.sympy.args[0]/num, num*soma_fat.sympy.args[1], evaluate=False) if fator_J.dict and num*abs(fator_J.expr)/fator_J.expr<0 else soma_fat.sympy
            arg_latex = soma_fat.latex[0]

        else: 
            
            soma_frac = self.FatorarFracao(num_soma_frac/den_soma_frac)
            arg_sympy, arg_latex = soma_frac.sympy, soma_frac.latex

        formato = namedtuple("formato", ["sympy", "latex"])

        return formato(sympy = arg_sympy, latex = arg_latex)
    
    def FatorComum(self, lista_exprs):

        gcd_num = self.FiltrarArgs(lista_exprs[0], {Number: Number}, Mul).expr
        razao = lista_exprs[0]/gcd_num
        bases = set(self.FiltrarArgs(razao, {}, Mul).dict.keys())
        args_pow = []

        for expr in lista_exprs:

            arg_num = self.FiltrarArgs(Mul(*expr.args) if isinstance(expr, Mul) else expr, {Number: Number}, Mul).expr

            if gcd_num==arg_num or (gcd_num.is_integer and arg_num.is_integer): gcd_num = -gcd(gcd_num, arg_num) if gcd_num<0 and arg_num<0 else gcd(gcd_num, arg_num)      
            else: gcd_num = -1 if gcd_num<0 and arg_num<0 else 1

            arg_pow = self.FiltrarArgs(expr, {}, Mul).dict

            args_pow.append(arg_pow)
            bases = bases & set(arg_pow.keys())
            
        args_pow = Mul(*[base**min(sum([arg_pow[base] for arg_pow in args_pow], [])) for base in bases])
        fator_comum = Mul(gcd_num, args_pow, evaluate=abs(gcd_num)==1 or args_pow==1)

        return fator_comum

    def String(self, num, prec):

        num_dec = len(str(prec).split('.')[1].rstrip('0')) if '.' in str(prec) else 0
        num = 0 if round(num*10**num_dec)/(10**num_dec) == -0.0 else num

        return f'{num:.{num_dec}f}'
