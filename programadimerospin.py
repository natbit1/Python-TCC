#DETERMINAÇÃO DO COMPORTAMENTO MAGNÉTICO DE UM SISTEMA DE DÍMEROS DESACOPLADOS DE SPINS SUJEITOS À INTERAÇÃO DE TROCA + INTERAÇÃO DIPOLAR

#importando funções e bibliotecas

from sympy.physics.matrices import Matrix
from sympy.physics.quantum import TensorProduct, Dagger
from sympy.physics.quantum.cg import CG
from sympy.physics.quantum.spin import JzKet
from sympy import *
from tkinter import *
from matplotlib import rcParams
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from collections import Counter
import matplotlib.pyplot as plt
import sympy as smp
import numpy as np
import matplotlib.ticker as ticker
import matplotlib.gridspec as gridspec

#Criando símbolos para parâmetros e variáveis

J = Symbol('J', real=True, constant=True,  positive=True)  #Constante de acoplamento magnético
N = Symbol('N', real=True, constant=True,  positive=True)  #Número de dímeros
k = Symbol('k', real=True, constant=True,  positive=True)  #Constante de Boltzmann
g = Symbol('g', real=True, constant=True,  positive=True)  #Constante giromagnética
μz = Symbol('μz', real=True, constant=True, positive=True)  #Momento magnético na direção z
μB = Symbol('μB', real=True, constant=True, positive=True)  #Magneton de Bohr
μ0 = Symbol('μ0', real=True, constant=True, positive=True)  #Permeabilidade magnética do vácuo
β = Symbol('β', real=True, constant=False, positive=True)  #Fator beta (β = 1/(kT))
x = Symbol('x', real=True, constant=False, positive=True)  #Variável de substituição
y = Symbol('y', real=True, constant=True, positive=False)  #Variável de substituição
T = Symbol('T', real=True, constant=False, positive=True)  #Variável de substituição
Bz = Symbol('Bz', real=True, constant=True, positive=True)  #Campo magnético na direção z
bz = Symbol('bz', real=True, constant=False, positive=True)  #bz = g*μB*Bz
D = Symbol('D', real=True, constant=True, positive=True) #Constante da interação dipolar
vp = Symbol('D', real=True, constant=True, positive=True) #Constante auxiliar positiva para cálculo de limite
vnp = Symbol('D', real=True, constant=True, positive=False) #Constante auxiliar não positiva para cálculo de limite
α = Symbol('D', real=True, constant=True, positive=True) #Constante auxiliar não positiva para cálculo de limite

#Dados de entrada (input)

# spin1 = smp.Rational(input("spin 1: "))
# spin2 = smp.Rational(input("spin 2: "))

# sinal_J = str(input("sinal de J: "))
# fator_J = int(sinal_J + '1')

# int_zmn_abs = smp.Rational(input("Intensidade Zeeman em valores absolutos: "))
# int_dip_abs = smp.Rational(input("Intensidade Dipolar em valores absolutos: "))

#Definindo parâmetros

# dim1 = int(2*spin1+1) #dimensão do espaço de estados do spin 1
# dim2 = int(2*spin2+1) #dimensão do espaço de estados do spin 2

# min_spin_total = ((spin1 - spin2)*(spin1 - spin2))**(1/2) #Valor minimo do spin total na base acoplada
# max_spin_total = spin1 + spin2 #Valor maximo do spin total na base acoplada

# const_J = fator_J*J #Constante J (carrega o sinal positivo ou negativo)

ℏ = 1  #Constante reduzida de Planck

rcParams['text.usetex'] = True

#Escopo do programa

class Sistema:

    def __init__(self, conj_spins, sinal_J, int_inter_abs):

        self.spins = conj_spins
        self.Numspins = len(conj_spins)
        self.sinal_J = sinal_J
        self.int_inter_abs = int_inter_abs
        self.Numinter = len(self._in)

    def Hamiltoniano(self): #ESSA FUNÇÃO CALCULA O HAMILTONIANO DO SISTEMA NA BASE ACOPLADA

        #Variáveis globais

        global Sz_ba
        global H_hei
        global H_zmn
        global H_dip
        global ba_sistema

        #Calculando as componentes e os operadores escada relativos a ambos os spins
        
        self.dim1 = int(2*self.spins[0]+1) #dimensão do espaço de estados do spin 1
        self.dim2 = int(2*self.spins[1]+1) #dimensão do espaço de estados do spin 2
        const_J = int(self.sinal_J + '1')*J

        bl_spin1 = Descrição('local', [self.spins[0]])
        bl_spin2 = Descrição('local', [self.spins[1]])
        ba_sistema = Descrição('acoplada', [self.spins[0], self.spins[1]])

        S1z_bl = TensorProduct(bl_spin1.RepMatricial('Sz'), eye(self.dim2)) #componente z de S1 na base local
        S2z_bl = TensorProduct(eye(self.dim1),bl_spin2.RepMatricial('Sz')) #componente z de S2 na base local
        S1p_bl = TensorProduct(bl_spin1.RepMatricial('S+'), eye(self.dim2)) #operador de levantamento do spin 1 na base local
        S2p_bl = TensorProduct(eye(self.dim1), bl_spin2.RepMatricial('S+')) #operador de levantamento do spin 2 na base local
        S1n_bl = TensorProduct(bl_spin1.RepMatricial('S-'), eye(self.dim2)) #operador de abaixamento do spin 1 na base local
        S2n_bl = TensorProduct(eye(self.dim1), bl_spin2.RepMatricial('S-')) #operador de abaixamento do spin 2 na base local

        Sz_ba = ba_sistema.RepMatricial('Sz') #componente z do spin total

        S1x_bl = Rational(1,2)*(S1p_bl + S1n_bl) #componente x de S1 na base local
        S2x_bl = Rational(1,2)*(S2p_bl + S2n_bl) #componente x de S2 na base local
        S1y_bl = -I*Rational(1,2)*(S1p_bl - S1n_bl) #componente y de S1 na base local
        S2y_bl = -I*Rational(1,2)*(S2p_bl - S2n_bl) #componente y de S2 na base local

        #Combinando operadores

        prod_comp_z = S1z_bl*S2z_bl #produto das componentes z
        comb_ops_desenv = S1x_bl*S2x_bl + S1y_bl*S2y_bl + prod_comp_z #desenvolvimento do produto -S1*S2 

        #Fazendo a transformaçao dos operadores para a base acoplada

        transf_bl_ba = Transformação([('local', [bl_spin1.Estados(), bl_spin2.Estados()]), ('acoplada', ba_sistema.Estados())])

        prod_comp_z_ba = transf_bl_ba.OpBaseFinal(prod_comp_z) #Diagonalizando o produto das componentes z
        comb_ops_ba = transf_bl_ba.OpBaseFinal(comb_ops_desenv) #Diagonalizando a matriz ProdOpsDesenv

        #Termos do hamiltoniano total

        H_hei = -const_J*comb_ops_ba #Hamiltoniano de Heisenberg
        H_zmn = bz*Sz_ba #Hamiltoniano de Zeemann
        H_dip = D*(prod_comp_z_ba - smp.Rational(1,3)*comb_ops_ba) #Hamiltoniano dipolar axial

        int_zmn_abs = self.int_inter_abs[0]
        int_dip_abs = self.int_inter_abs[1]

        H_zmn = H_zmn.subs(bz,int(bool(int_zmn_abs))*bz) 
        H_dip = H_dip.subs(D,int(bool(int_dip_abs))*D)

        #Hamiltoniano total:

        H_total = H_hei + H_zmn + H_dip

        return H_total
    
    def FunçãoDePartição(self): #ESSA FUNÇÃO CALCULA A FUNÇÃO DE PARTIÇÃO DO SISTEMA A PARTIR DO HAMILTONIANO

        global exp_H #Variável global

        exp_H = exp(-β*self.Hamiltoniano(self.spins[0],self.spins[1])) #Matriz exponencial do Hamiltoniano
        Z = exp_H.trace() #Calculando o traço da matriz exponencial -β*HAMILTONIANO()

        return Z

    def Propriedades(self, funcao): #ESSA FUNÇÃO CALCULA AS FUNÇÕES DENSIDADES TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO
        
        #Variáveis globais

        global S_total

        #Funções termodinâmicas e magnéticas

        if funcao == 'energia_interna_reduzida':

            u = simplify(-diff(ln(self.FunçãoDePartição()),β))

            return u
        
        if funcao == 'entropia_reduzida':

            s = simplify(k*(-β*diff(ln(self.FunçãoDePartição()),β) + ln(self.FunçãoDePartição())))

            return s
        
        if funcao == 'energia_livre_helmholtz_reduzida':

            f = -ln(self.FunçãoDePartição())/β

            return f
        
        if funcao == 'calor_especifico':

            c = simplify((k*β**2)*diff(ln(self.FunçãoDePartição()),β,2))

            return c
        
        if funcao == 'magnetizacao_reduzida':

            prod_Sz_exp = Sz_ba*exp_H
            mz = -g*μB*prod_Sz_exp.trace()

            return mz
        
        if funcao == 'susceptibilidade_magnetica_reduzida':

            S2_ba = ba_sistema.RepMatricial('Sq') #operador S2 na base acoplada

            S_total = (S2_ba + Rational(1,4)*eye(self.dim1*self.dim2))**Rational(1,2) - Rational(1,2)*eye(self.dim1*self.dim2) #Matriz spin total

            comb_S2_exp = (2*S_total + eye(self.dim1*self.dim2))*S2_ba*exp_H #expressão combinada de S2_ba e de exp_H

            χ = smp.Rational(1,3)*(g*μB)**2*β*comb_S2_exp.trace()/self.FunçãoDePartição()

            return χ
        
    def limite_propriedade(func_entrada, valor_limite): #ESSA FUNÇÃO CALCULA O LIMITE DE UMA FUNÇÃO DENSIDADE

        if func_entrada[0] == 'entropia_reduzida': func = func_entrada[1]/k
        elif func_entrada[0] == 'magnetizacao_reduzida': func = func_entrada[1]/(g*μB)
        elif func_entrada[0] == 'susceptibilidade_magnetica_reduzida': func = func_entrada[1]/(β*(g*μB)**2)
        else: func = func_entrada[1]

        lim_func = limit(func,β,valor_limite)

        return lim_func

class Descrição:

    def __init__(self, base, conj_spins):

        self.base = base
        self.bool = self.base=='acoplada'
        self.lista_spins = conj_spins
        self.num_spins = len(conj_spins)
        self.obs_comp = ['S2', 'Sz']
        
    def Estados(self):

        spin_min = np.diff([0] + sorted(self.lista_spins[0:int(self.bool)+1]))[-1]
        spin_max = sum([spin for spin in self.lista_spins])
        val_spins = self.lista_spins + [spin_max for i in range(self.num_spins)]
        lista_estados = []

        while val_spins[-2] >= spin_min:

            min_comp_z, max_comp_z = -val_spins[-2*int(self.bool)], val_spins[-2*int(self.bool)] - 1

            while val_spins[-1] >= min_comp_z:

                estado_ket = JzKet(str(val_spins[-2]), str(val_spins[-1]))
                lista_estados.append(estado_ket)
                val_spins[-1] = val_spins[-1] - 1

            val_spins[-2], val_spins[-1] = val_spins[-2] - 1, max_comp_z

        return lista_estados

    def DadoSpin(self, dado, estado):

        global dados

        self.dado = dado
        self.est = estado
        dados = ['momento_angular', 'projeção_z']
        dado_spin = (int(self.dado==dados[0])*self.est.j + int(self.dado==dados[1])*self.est.m)*ℏ

        return dado_spin
    
    def Autovalor(self, operador, estado):

        dados = ['momento_angular', 'projeção_z']
        self.op = operador
        self.est = estado
        bool1 = operador not in self.obs_comp
        bool2 = operador=='Sz'
        bool3 = '-' in operador
        auto_valor = (sum([(-1)**j*prod([self.DadoSpin(dados[int(bool2) + j], self.est) + i*(-1)**(int(bool3)*j) for i in range(2-int(bool2))]) 
                    for j in range(int(bool1)+1)]))**Rational(1 - bool1/2)
        
        return auto_valor
    
    def RepMatricial(self, operador):

        self.op = operador
        bool1 = '+' in operador
        bool2 = '-' in operador
        ests = self.Estados()                
        matriz_op = Matrix([[self.Autovalor(self.op, ests[col])*(Dagger(ests[lin])*(ests + [JzKet(0,0)])[col-int(bool1)+int(bool2)]).doit() 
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

class Plotagem:

    def __init__(self, plot):

        self.plot = plot

    def Diagramas(self): 

        global spin1
        global spin2
        global int_zmn_abs
        global int_dip_abs
        global dim1
        global dim2
        global min_spin_total
        global max_spin_total
        global const_J

        spin1 = Rational(entr_spin1.get())
        spin2 = Rational(entr_spin2.get())
        int_zmn_abs = Rational(entr_int_zmn.get())
        int_dip_abs = Rational(entr_int_dip.get())
        
        sinal_J = int(val_logico_cb[0])*'+' - int(val_logico_cb[1])*'-'

        dim1 = int(2*spin1+1) #dimensão do espaço de estados do spin 1
        dim2 = int(2*spin2+1) #dimensão do espaço de estados do spin 2

        min_spin_total = abs(spin1 - spin2) #Valor minimo do spin total na base acoplada
        max_spin_total = spin1 + spin2 #Valor maximo do spin total na base acoplada

        #IMPRIMIR_SAIDA()

        #Inicializando variáveis

        lista_diags_num = [] #lista de armazenamento das diagonais das matrizes
        cont_elements = [] #lista de contagem dos elementos da diagonal

        #Fazendo todas combinações possíveis das interações
        
        H_hei = Sistema([spin1, spin2], sinal_J, [0, 0]).Hamiltoniano()
        H_hei_zmn = Sistema([spin1, spin2], sinal_J, [1, 0]).Hamiltoniano()
        H_hei_dip = Sistema([spin1, spin2], sinal_J, [0, 1]).Hamiltoniano()
        H_hei_dip_zmn = Sistema([spin1, spin2], sinal_J, [1, 1]).Hamiltoniano()

        #Extraindo a diagonal principal das matrizes das interações em valores absolutos 

        diag_H_hei = list(H_hei.diagonal()/J) #Diagonal principal hamiltoniano de Heisenberg
        diag_H_hei_zmn = list(H_hei_zmn.diagonal().subs(bz,int_zmn_abs*J)/J) #Diagonal principal hamiltoniano de Heisenberg + Zeeman
        diag_H_hei_dip = list(H_hei_dip.diagonal().subs(D,int_dip_abs*J)/J) #Diagonal principal hamiltoniano de Heisenberg + Dipolar
        diag_H_hei_dip_zmn = list(H_hei_dip_zmn.diagonal().subs(bz,int_zmn_abs*J).subs(D,int_dip_abs*J)/J) #Diagonal principal hamiltoniano de Heisenberg + Dipolar + Zeeman

        #Construindo a matriz das diagonais

        lista_diags_num.append(diag_H_hei)

        if int_zmn_abs != 0: lista_diags_num.append(diag_H_hei_zmn)
        if int_dip_abs != 0: lista_diags_num.append(diag_H_hei_dip)
        if int_zmn_abs != 0 and int_dip_abs != 0: lista_diags_num.append(diag_H_hei_dip_zmn)

        lista_nums = [valor for sublist in lista_diags_num for valor in sublist]

        #Fazendo a contagem dos elementos das diagonais

        for i in range(0, len(lista_diags_num)): cont_elements.append(list(Counter(lista_diags_num[i]).items()))

        #Parâmetros de ajuste do diagrama

        min_x, max_x = 0, 10 #Limites de plotagem para o eixo x

        fator_ajuste = 1.2 #Fator de ajuste de expansão vertical

        min_energia = float(min(lista_nums))*fator_ajuste #Mínimo de energia
        max_energia = float(max(lista_nums))*fator_ajuste #Máximo de energia

        larg_coluna_1 = 4 #largura da coluna quando há apenas uma interação
        larg_colunas_2 = 3 #largura das colunas quando há duas interações
        larg_colunas_3 = 2 #largura das colunas quando há todas as interações

        esp_colunas_2 = 3 #Espaçamento entre as colunas quando há duas interações
        esp_colunas_3 = 2 #Espaçamento entre as colunas quando há todas as interações

        larg_linha_niveis = 6 #largura da linha dos níveis de energia
        larg_linha_trac = 1.5 #largura da linha tracejada entre as colunas

        cor_linha_trac = '#858585' #cor da linha tracejada

        #Tamanho da fonte das linhas de nível

        tam_txt_nvl_1 = 20 #Heisenberg
        tam_txt_nvl_2 = 15 #Heisenberg + Zeeman ou Heisenberg + Dipolar
        tam_txt_nvl_3 = 10 #Heisenberg + Dipolar + Zeeman

        #Margem do texto em relação às linhas de nível

        marg_texto_nivel_1 = 0.06*(max_energia - min_energia) #Heisenberg
        marg_texto_nivel_2 = 0.05*(max_energia - min_energia) #Heisenberg + Zeeman ou Heisenberg + Dipolar
        marg_texto_nivel_3 = 0.04*(max_energia - min_energia) #Tamanho da fonte (Heisenberg + Dipolar + Zeeman

        #Legenda das colunas

        leg_hei = "Heisenberg isotrópico" #Heisenberg
        leg_hei_zmn = "Heisenberg isotrópico + Zeeman" #Heisenberg + Zeeman
        leg_hei_dip = "Heisenberg isotrópico + Dipolar axial" #Heisenberg + Dipolar
        leg_hei_dip_zmn = "Heisenberg isotrópico + Dipolar axial + Zeeman" #Heisenberg + Dipolar + Zeeman

        #Tamanho da fonte

        tam_leg_cols_1 = 30 #Heisenberg
        tam_leg_cols_2 = 22 #Heisenberg + Zeeman ou Heisenberg + Dipolar
        tam_leg_cols_3 = 14 #Heisenberg + Dipolar + Zeeman

        #Margem em relação à linha de nível mais baixa

        marg_leg_cols_1 = 0.12*(max_energia - min_energia) #Heisenberg
        marg_leg_cols_2 = 0.11*(max_energia - min_energia) #Heisenberg + Zeeman ou Heisenberg + Dipolar
        marg_leg_cols_3 = 0.10*(max_energia - min_energia) #Tamanho da fonte (Heisenberg + Dipolar + Zeeman

        cor_texto_diagrama = 'black' #cor do texto

        plt.clf() #Deletando gráfico anterior

        plt.axis('off') #Desativando eixos

        plt.xlim(min_x,max_x)
        plt.ylim(min_energia, max_energia)

        #Caso houver APENAS Heisenberg, APENAS os níveis de energia dele são plotados

        if int_zmn_abs == 0 and int_dip_abs == 0:

            for i in range(0, len(cont_elements[0])):
            
                niveis_hei_x = [(min_x + max_x - larg_coluna_1)/2, (min_x + max_x + larg_coluna_1)/2]
                niveis_hei_y = [cont_elements[0][i][0], cont_elements[0][i][0]]

                indices_energia = [ind for ind, energia in enumerate(diag_H_hei) if energia == cont_elements[0][i][0]]
                str_latex_nivel = self.TextoDiagrama(cont_elements[0][i][0], indices_energia, diag_H_hei)

                if cont_elements[0][i][0] == min(diag_H_hei): cor_linha_1 = '#5a948c'
                else: cor_linha_1 = '#9dfcf0'

                plt.plot(niveis_hei_x, niveis_hei_y, marker = None, color = cor_linha_1, linewidth = larg_linha_niveis)
                plt.text((min_x + max_x)/2, cont_elements[0][i][0] + marg_texto_nivel_1, str_latex_nivel, fontsize = tam_txt_nvl_1, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

            plt.text((min_x + max_x)/2, min(diag_H_hei) - marg_leg_cols_1, leg_hei, fontsize = tam_leg_cols_1, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

        #Caso houver Heisenberg + Zeeman OU dipolar, os níveis de energia de AMBAS interações também são plotados

        elif (int_zmn_abs != 0 and int_dip_abs == 0) or (int_zmn_abs == 0 and int_dip_abs != 0):

            #Níveis de energia de Heisenberg

            for i in range(0, len(cont_elements[0])): 
                
                niveis_hei_x = [(min_x + max_x - esp_colunas_2)/2 - larg_colunas_2, (min_x + max_x - esp_colunas_2)/2]
                niveis_hei_y = [cont_elements[0][i][0], cont_elements[0][i][0]]

                indices_energia = [ind for ind, energia in enumerate(diag_H_hei) if energia == cont_elements[0][i][0]]
                str_latex_nivel = self.TextoDiagrama(cont_elements[0][i][0], indices_energia, diag_H_hei)

                if cont_elements[0][i][0] == min(diag_H_hei): cor_linha_1 = '#5a948c'
                else: cor_linha_1 = '#9dfcf0'

                plt.plot(niveis_hei_x, niveis_hei_y, marker = None, color = cor_linha_1, linewidth = larg_linha_niveis)
                plt.text((min_x + max_x - esp_colunas_2 - larg_colunas_2)/2, cont_elements[0][i][0] + marg_texto_nivel_2, str_latex_nivel, fontsize = tam_txt_nvl_2, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')
            
            #Linhas conectando os níveis Heisenberg e Heisenberg + dipolar

            for i in range(0, dim1*dim2):

                ln1_hei_dip_x = [(min_x + max_x - esp_colunas_2)/2, (min_x + max_x)/2]
                ln1_hei_dip_y = [lista_diags_num[0][i], lista_diags_num[1][i]]

                ln2_hei_dip_x = [(min_x + max_x)/2, (min_x + max_x + esp_colunas_2)/2]
                ln2_hei_dip_y = [lista_diags_num[1][i], lista_diags_num[1][i]]

                plt.plot(ln1_hei_dip_x, ln1_hei_dip_y, ln2_hei_dip_x, ln2_hei_dip_y, marker = None, color = cor_linha_trac, linestyle='--', linewidth = larg_linha_trac)

            if int_zmn_abs != 0:

                #Níveis de energia de Heisenberg + Zeeman

                for i in range(0, len(cont_elements[1])):

                    niveis_hei_zmn_x = [(min_x + max_x + esp_colunas_2)/2, (min_x + max_x + esp_colunas_2)/2 + larg_colunas_2]
                    niveis_hei_zmn_y = [cont_elements[1][i][0], cont_elements[1][i][0]]

                    indices_energia = [ind for ind, energia in enumerate(diag_H_hei_zmn) if energia == cont_elements[1][i][0]]
                    str_latex_nivel = self.TextoDiagrama(cont_elements[1][i][0], indices_energia, diag_H_hei_zmn)

                    if cont_elements[1][i][0] == min(diag_H_hei_zmn): cor_linha_2 = '#a36767'
                    else: cor_linha_2 = '#f29191'

                    plt.plot(niveis_hei_zmn_x, niveis_hei_zmn_y, marker = None, color = cor_linha_2, linewidth = larg_linha_niveis)
                    plt.text((min_x + max_x + esp_colunas_2 + larg_colunas_2)/2, cont_elements[1][i][0] + marg_texto_nivel_2, str_latex_nivel, fontsize = tam_txt_nvl_2, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

                plt.text((min_x + max_x - esp_colunas_2 - larg_colunas_2)/2, min(diag_H_hei_zmn) - marg_leg_cols_2, leg_hei, fontsize = tam_leg_cols_2, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')
                plt.text((min_x + max_x + esp_colunas_2 + larg_colunas_2)/2, min(diag_H_hei_zmn) - marg_leg_cols_2, leg_hei_zmn, fontsize = tam_leg_cols_2, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

            if int_dip_abs != 0:

                #Níveis de energia de Heisenberg + dipolar

                for i in range(0, len(cont_elements[1])):

                    niveis_hei_dip_x = [(min_x + max_x + esp_colunas_2)/2, (min_x + max_x + esp_colunas_2)/2 + larg_colunas_2]
                    niveis_hei_dip_y = [cont_elements[1][i][0], cont_elements[1][i][0]]

                    indices_energia = [ind for ind, energia in enumerate(diag_H_hei_dip) if energia == cont_elements[1][i][0]]
                    str_latex_nivel = self.TextoDiagrama(cont_elements[1][i][0], indices_energia, diag_H_hei_dip)

                    if cont_elements[1][i][0] == min(diag_H_hei_dip): cor_linha_2 = '#a36767'
                    else: cor_linha_2 = '#f29191'

                    plt.plot(niveis_hei_dip_x, niveis_hei_dip_y, marker = None, color = cor_linha_2, linewidth = larg_linha_niveis)
                    plt.text((min_x + max_x + esp_colunas_2 + larg_colunas_2)/2, cont_elements[1][i][0] + marg_texto_nivel_2, str_latex_nivel, fontsize = tam_txt_nvl_2, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')
        
                plt.text((min_x + max_x - esp_colunas_2 - larg_colunas_2)/2, min(diag_H_hei_dip) - marg_leg_cols_2, leg_hei, fontsize = tam_leg_cols_2, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')
                plt.text((min_x + max_x + esp_colunas_2 + larg_colunas_2)/2, min(diag_H_hei_dip) - marg_leg_cols_2, leg_hei_dip, fontsize = tam_leg_cols_2, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

        #Caso houver Heisenberg junto com Zeeman e dipolar, terá os diagramas de Heisenberg, Heisenberg + dipolar e Heisenberg + dipolar + Zeeman

        else: 

            #Níveis de energia de Heisenberg

            for i in range(0, len(cont_elements[0])): 
                
                niveis_hei_x = [(min_x + max_x - 3*larg_colunas_3)/2 - esp_colunas_3, (min_x + max_x - larg_colunas_3)/2 - esp_colunas_3]
                niveis_hei_y = [cont_elements[0][i][0], cont_elements[0][i][0]]

                indices_energia = [ind for ind, energia in enumerate(diag_H_hei) if energia == cont_elements[0][i][0]]
                str_latex_nivel = self.TextoDiagrama(cont_elements[0][i][0], indices_energia, diag_H_hei)

                if cont_elements[0][i][0] == min(diag_H_hei): cor_linha_1 = '#5a948c'
                else: cor_linha_1 = '#9dfcf0'

                plt.plot(niveis_hei_x, niveis_hei_y, marker = None, color = cor_linha_1, linewidth = larg_linha_niveis)
                plt.text((min_x + max_x)/2 - larg_colunas_3 - esp_colunas_3, cont_elements[0][i][0] + marg_texto_nivel_3, str_latex_nivel, fontsize = tam_txt_nvl_3, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')
        
            plt.text((min_x + max_x)/2 - larg_colunas_3 - esp_colunas_3, min(diag_H_hei_dip_zmn) - marg_leg_cols_3, leg_hei, fontsize = tam_leg_cols_3, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')
            
            #Níveis de energia de Heisenberg + dipolar

            for i in range(0, len(cont_elements[2])): 
                
                niveis_hei_dip_x = [(min_x + max_x - larg_colunas_3)/2, (min_x + max_x + larg_colunas_3)/2]
                niveis_hei_dip_y = [cont_elements[2][i][0], cont_elements[2][i][0]]

                indices_energia = [ind for ind, energia in enumerate(diag_H_hei_dip) if energia == cont_elements[2][i][0]]
                str_latex_nivel = self.TextoDiagrama(cont_elements[2][i][0], indices_energia, diag_H_hei_dip)

                if cont_elements[2][i][0] == min(diag_H_hei_dip): cor_linha_2 = '#a36767'
                else: cor_linha_2 = '#f29191'

                plt.plot(niveis_hei_dip_x, niveis_hei_dip_y, marker = None, color = cor_linha_2, linewidth = larg_linha_niveis)
                plt.text((min_x + max_x)/2, cont_elements[2][i][0] + marg_texto_nivel_3, str_latex_nivel, fontsize = tam_txt_nvl_3, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

            plt.text((min_x + max_x)/2, min(diag_H_hei_dip_zmn) - marg_leg_cols_3, leg_hei_dip, fontsize = tam_leg_cols_3, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

            #Níveis de energia de Heisenberg + dipolar + Zeeman

            for i in range(0, len(cont_elements[3])): 
                
                niveis_hei_dip_zmn_x = [(min_x + max_x + larg_colunas_3)/2 + esp_colunas_3, (min_x + max_x + 3*larg_colunas_3)/2 + esp_colunas_3]
                niveis_hei_dip_zmn_y = [cont_elements[3][i][0], cont_elements[3][i][0]]

                indices_energia = [ind for ind, energia in enumerate(diag_H_hei_dip_zmn) if energia == cont_elements[3][i][0]]
                str_latex_nivel = self.TextoDiagrama(cont_elements[3][i][0], indices_energia, diag_H_hei_dip_zmn)

                if cont_elements[3][i][0] == min(diag_H_hei_dip_zmn): cor_linha_3 = '#869e5d'
                else: cor_linha_3 = '#c7eb8a'

                plt.plot(niveis_hei_dip_zmn_x, niveis_hei_dip_zmn_y, marker = None, color = cor_linha_3, linewidth = larg_linha_niveis)
                plt.text((min_x + max_x)/2 + larg_colunas_3 + esp_colunas_3, cont_elements[3][i][0] + marg_texto_nivel_3, str_latex_nivel, fontsize = tam_txt_nvl_3, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

            plt.text((min_x + max_x)/2 + larg_colunas_3 + esp_colunas_3, min(diag_H_hei_dip_zmn) - marg_leg_cols_3, leg_hei_dip_zmn, fontsize = tam_leg_cols_3, fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

            #Linhas tracejadas conectando os níveis 

            for i in range(0, dim1*dim2):

                #Linhas conectando os níveis Heisenberg e Heisenberg + Dipolar

                ln1_hei_dip_x = [(min_x + max_x - larg_colunas_3)/2 - esp_colunas_3, (min_x + max_x - larg_colunas_3)/2 - esp_colunas_3/2]
                ln1_hei_dip_y = [lista_diags_num[0][i], lista_diags_num[2][i]]

                ln2_hei_dip_x = [(min_x + max_x - larg_colunas_3)/2 - esp_colunas_3/2, (min_x + max_x - larg_colunas_3)/2]
                ln2_hei_dip_y = [lista_diags_num[2][i], lista_diags_num[2][i]]

                plt.plot(ln1_hei_dip_x, ln1_hei_dip_y, ln2_hei_dip_x, ln2_hei_dip_y, marker = None, color = cor_linha_trac, linestyle='--', linewidth = larg_linha_trac)

                #Linhas conectando os níveis Heisenberg + Dipolar e Heisenberg + Dipolar + Zeeman

                ln1_hei_dip_zmn_x = [(min_x + max_x + larg_colunas_3)/2, (min_x + max_x + larg_colunas_3)/2 + esp_colunas_3/2]
                ln1_hei_dip_zmn_y = [lista_diags_num[2][i], lista_diags_num[3][i]]

                ln2_hei_dip_zmn_x = [(min_x + max_x + larg_colunas_3)/2 + esp_colunas_3/2, (min_x + max_x + larg_colunas_3)/2 + esp_colunas_3]
                ln2_hei_dip_zmn_y = [lista_diags_num[3][i], lista_diags_num[3][i]]

                plt.plot(ln1_hei_dip_zmn_x, ln1_hei_dip_zmn_y, ln2_hei_dip_zmn_x, ln2_hei_dip_zmn_y, marker = None, color = cor_linha_trac, linestyle='--', linewidth = larg_linha_trac)

        canvas.draw()

    # def LinhasNíveis():

    #     for i in range(0, len(cont_elements[0])):
            
    #         niveis_hei_x = [(min_x + max_x - larg_coluna_1)/2, (min_x + max_x + larg_coluna_1)/2]
    #         niveis_hei_y = [cont_elements[0][i][0], cont_elements[0][i][0]]

    #         indices_energia = [ind for ind, energia in enumerate(diag_H_hei) if energia == cont_elements[0][i][0]]
    #         str_latex_nivel = texto_diagrama(cont_elements[0][i][0], indices_energia, diag_H_hei)

    #         if cont_elements[0][i][0] == min(diag_H_hei): cor_linha_1 = '#5a948c'
    #         else: cor_linha_1 = '#9dfcf0'

    #         plt.plot(niveis_hei_x, niveis_hei_y, marker = None, color = cor_linha_1, linewidth = larg_linha_niveis)
    #         plt.text((min_x + max_x)/2, cont_elements[0][i][0] + marg_texto_nivel_1, str_latex_nivel, fontsize = tam_txt_nvl_1, 
    #                  fontweight='bold', color = cor_texto_diagrama, ha='center', va='center')

    def TextoDiagrama(self, energia, indices_energia, lista_energias):

        self.energia = energia 
        self.lista_energias = lista_energias
        self.indices_energia = indices_energia
        str_latex_kets = ""

        lista_niveis = sorted(list(set(self.lista_energias))) #Obtendo lista de níveis de energia

        str_energia = str(self.energia) #formatando o valor da energia numa string

        if str_energia[0]=='-': sinal_energia = "-" #Se o primeiro caractere da string for o sinal negativo, ele é guardado
        else: #Caso contrário,
            
            str_energia = "+" + str_energia #é somado um sinal positivo no início da string
            sinal_energia = "" #e a variável sinal_termo assume um valor vazio

        if val_logico_cb[0] == True: str_J = "J"
        else: str_J = "|J|"

        if "/" in str_energia: #Se houver barra de divisão na string, o numerador e o denominador da fração são separados

            str_num_energia = str_energia[1:str_energia.index("/")]

            if str_num_energia == "1": str_num_energia = ""

            str_den_energia = str_energia[str_energia.index("/")+1:]
            str_latex_energia = r"\frac{" + str_num_energia + str_J + "}{" + str_den_energia + "}"

        else: 
            
            str_num_energia = str_energia[1:]

            if str_num_energia == "1": str_num_energia = ""

            str_latex_energia = str_num_energia + str_J

        str_latex_energia = "$E_" + str(lista_niveis.index(energia) + 1) + " = " + sinal_energia + str_latex_energia + "$"

        #Construindo a lista de estados da base acoplada

        diag_spin_total = list(S_total.diagonal())
        diag_Sz_ba = list(Sz_ba.diagonal())
        lista_estados = list(zip(diag_spin_total, diag_Sz_ba))

        for j in range(0, len(indices_energia)):

            estado = lista_estados[indices_energia[j]]
            ket = r"$\left|" + str(estado[0]) + ", " + str(estado[1]) + r"\right\rangle$"

            str_latex_kets = str_latex_kets + ', ' + ket

        texto_nivel = texto_nivel[1:]
        str_latex_nivel = r"\bf{" + str_latex_energia + "; " + str_latex_kets[1:] + "}"

        return str_latex_nivel

    # def Graficos():

        """#Plotando gráfico das quantidades magnéticas e termodinâmicas do sistema

        #Função energia interna reduzida dividida por J

        # J>0

        uJpr = uJp/J
        uxp = uJpr.subs(J*β,1/x) #Mudança de variável

        # J<0

        uJnr = uJn/(-J)
        uxn = uJnr.subs(J*β,1/x) #Mudança de variável

        #Função entropia reduzida dividida por k

        # J>0

        sJpr = sJp/k
        sxp = sJpr.subs(J*β,1/x) #Mudança de variável

        # J<0

        sJnr = sJn/k
        sxn = sJnr.subs(J*β,1/x) #Mudança de variável

        #Função energia livre de Helmholtz dividida por J

        # J>0

        fJpr = simplify(fJp/J)
        fxp = fJpr.subs(J*β,1/x) #Mudança de variável

        # J<0

        fJnr = simplify(fJn/(-J))
        fxn = fJnr.subs(J*β,1/x) #Mudança de variável


        #Função calor específico dividido por k/J

        # J>0

        cJpr = cJp/k
        cxp = cJpr.subs(J*β,1/x) #Mudança de variável

        # J<0
        cJnr = cJn/k
        cxn = cJnr.subs(J*β,1/x) #Mudança de variável

        #Função susceptibilidade magnética dividida por (μ0*β*(g*μB)**2)

        # J>0

        χxp = FJp.subs(J*β,1/x) #Mudança de variável

        # J<0

        χxn = FJn.subs(J*β,1/x) #Mudança de variável



        X, Ux1, Ux2, Sx1, Sx2, Fx1, Fx2, Cx1, Cx2, χx1, χx2 = [],[],[],[],[],[],[],[],[],[],[]

        for i in range(1,401,1):
            X.append(10/((401-i)**1.1))
            Ux1.append(uxp.subs(x,10/((401-i)**1.1)))
            Ux2.append(uxn.subs(x,10/((401-i)**1.1)))
            Sx1.append(sxp.subs(x,10/((401-i)**1.1)))
            Sx2.append(sxn.subs(x,10/((401-i)**1.1)))
            Fx1.append(fxp.subs(x,10/((401-i)**1.1)))
            Fx2.append(fxn.subs(x,10/((401-i)**1.1)))
            Cx1.append(cxp.subs(x,10/((401-i)**1.1)))
            Cx2.append(cxn.subs(x,10/((401-i)**1.1)))
            χx1.append(χxp.subs(x,10/((401-i)**1.1)))
            χx2.append(χxn.subs(x,10/((401-i)**1.1)))
            
        fig = plt.figure()
        gs = gridspec.GridSpec(20,20)
        ax1 = plt.subplot(gs[0:5,0:9])
        ax2 = plt.subplot(gs[0:5,10:19])
        ax3 = plt.subplot(gs[6:11,0:9])
        ax4 = plt.subplot(gs[6:11,10:19])
        ax5 = plt.subplot(gs[12:17,5:14])
        plt.subplots_adjust(left=0.1, bottom=0.1, right=0.9, top=1.2, wspace=0.4, hspace=0.6)

        #Plotando gráfico da energia interna reduzida
            
        ax1.xaxis.set(ticks_position='bottom', major_locator = ticker.MultipleLocator(2))
        ax1.yaxis.set(ticks_position='left', major_locator = ticker.MultipleLocator(0.5))
        ax1.tick_params(axis='both', which='major', pad=1, labelsize=5)
        ax1.set_xlim(0,10)
        ax1.set_ylim(-0.3,0.8)
        ax1.set_xlabel('kT/J', labelpad=0, fontsize=5, fontweight='bold')
        ax1.set_ylabel('U/NJ', labelpad=0, fontsize=5, fontweight='bold')
        ax1.plot(X,Ux1,label='J>0')
        ax1.plot(X,Ux2,label='J<0')
        ax1.legend(loc='upper right', prop={'size': 6})

        #Plotando gráfico da entropia reduzida

        ax2.xaxis.set(ticks_position='bottom', major_locator = ticker.MultipleLocator(1))
        ax2.yaxis.set(ticks_position='left', major_locator = ticker.MultipleLocator(0.4))
        ax2.tick_params(axis='both', which='major', pad=1, labelsize=5)
        ax2.set_xlim(0,6)
        ax2.set_ylim(0,1.6)
        ax2.set_xlabel('kT/J', labelpad=0, fontsize=5, fontweight='bold')
        ax2.set_ylabel('S/Nk', labelpad=0, fontsize=5, fontweight='bold')
        ax2.plot(X,Sx1,label='J>0')
        ax2.plot(X,Sx2,label='J<0')
        ax2.legend(loc='lower right', prop={'size': 6})

        #Plotando gráfico da energia de Helmholtz reduzida

        ax3.xaxis.set(ticks_position='bottom', major_locator = ticker.MultipleLocator(0.5))
        ax3.yaxis.set(ticks_position='left', major_locator = ticker.MultipleLocator(0.5))
        ax3.tick_params(axis='both', which='major', pad=1, labelsize=5)
        ax3.set_xlim(0,1.5)
        ax3.set_ylim(-2,2)
        ax3.set_xlabel('kT/J', labelpad=0, fontsize=5, fontweight='bold')
        ax3.set_ylabel('F/NJ', labelpad=0, fontsize=5, fontweight='bold')
        ax3.plot(X,Fx1,label='J>0')
        ax3.plot(X,Fx2,label='J<0')
        ax3.legend(loc='center right', prop={'size': 6})

        #Plotando gráfico do calor específico

        ax4.xaxis.set(ticks_position='bottom', major_locator = ticker.MultipleLocator(0.5))
        ax4.yaxis.set(ticks_position='left', major_locator = ticker.MultipleLocator(0.2))
        ax4.tick_params(axis='both', which='major', pad=1, labelsize=5)
        ax4.set_xlim(0,3)
        ax4.set_ylim(0,1.2)
        ax4.set_xlabel('kT/J', labelpad=0, fontsize=5, fontweight='bold')
        ax4.set_ylabel('c/k', labelpad=0, fontsize=5, fontweight='bold')
        ax4.plot(X,Cx1,label='J>0')
        ax4.plot(X,Cx2,label='J<0')
        ax4.legend(loc='upper right', prop={'size': 6})

        #Plotando gráfico da susceptibilidade magnética

        ax5.xaxis.set(ticks_position='bottom', major_locator = ticker.MultipleLocator(1))
        ax5.yaxis.set(ticks_position='left', major_locator = ticker.MultipleLocator(0.1))
        ax5.tick_params(axis='both', which='major', pad=1, labelsize=5)
        ax5.set_xlim(0,8)
        ax5.set_ylim(0,0.7)
        ax5.set_xlabel('kT/J', labelpad=0, fontsize=5, fontweight='bold')
        ax5.set_ylabel('χT/μ0*(g*μB)²/k', labelpad=0, fontsize=5, fontweight='bold')
        ax5.plot(X,χx1,label='J>0')
        ax5.plot(X,χx2,label='J<0')
        ax5.legend(loc='lower right', prop={'size': 6})

        plt.show()

        def IMPRIMIR_SAIDA():

            H_total = HAMILTONIANO(spin1,spin2) #Hamiltoniano total

            str_matriz_H = "" #inicializando a string da matriz do hamiltoniano
            str_c = "" #inicializando a string de caracteres "c" para o comando LaTeX

            if int_zmn_abs == 0 and int_dip_abs == 0: nome_var_H = "H"      
            else: nome_var_H = "H_{total}"

            for elemento in range(0, dim1**2*dim2**2): #esse laço varre toda a matriz do hamiltoniano, sendo que dim1**2*dim2**2 é o número de elementos da matriz

                if elemento<dim1*dim2: str_c = str_c + "c" #o número de caracteres "c" é a dimensão máxima da matriz
                
                str_elemento = str(H_total[elemento]) #formatando cada elemento da matriz do hamiltoniano numa string
                str_elemento_mod = str_elemento.replace(" ","")  #removendo os espaços vazios

                if str_elemento[0]=='-': #Se o primeiro caractere da string for o sinal "-":

                    str_elemento_mod = str_elemento_mod + "+" #é somado o sinal "+" no final da string
                    sinal_termo = "-" #e o sinal é guardado
                    
                else: #Caso contrário, se for o sinal "+":

                    str_elemento_mod = "+" + str_elemento_mod + "+" #é somado o sinal "+" no início e no fim da string
                    sinal_termo = "" #e uma string vazia é guardada na variável sinal_termo 

                list_index_sinais = [i for i, char in enumerate(str_elemento_mod) if char == '+' or char == '-'] #lista dos índices dos sinais "+" e "-" da string modificada

                for i in range(0,len(list_index_sinais)-1): #esse laço varre os termos (heisenberg, zeeman e dipolar) em cada elemento

                    str_termo = str_elemento_mod[list_index_sinais[i]:list_index_sinais[i+1]]

                    if i>0: sinal_termo = " " + str_termo[0] + " "

                    if "b" in str_termo: str_termo = str_termo[0:str_termo.index("b")+1] + "_" + str_termo[str_termo.index("b")+1:] #adicionando 
                    if "*" in str_termo: str_termo = str_termo[0:str_termo.index("*")] + str_termo[str_termo.index("*")+1:] #removendo o sinal "*" da string 
                    if "/" in str_termo:

                        str_num_termo = str_termo[1:str_termo.index("/")]
                        str_den_termo = str_termo[str_termo.index("/")+1:]

                        str_latex_termo = r"\frac{" + str_num_termo + "}{" + str_den_termo + "}"

                    else: str_latex_termo = str_termo[1:]

                    str_matriz_H = str_matriz_H + sinal_termo + str_latex_termo

                if elemento < dim1**2*dim2**2 - 1 and (elemento+1)%(dim1*dim2)!=0: str_matriz_H = str_matriz_H + " & "
                if elemento < dim1**2*dim2**2 - dim1*dim2 and (elemento+1)%(dim1*dim2)==0: str_matriz_H = str_matriz_H + r" \\ "
                        
            latex_matriz_H = "$" + nome_var_H + r" = \left(\begin{array}{" + str_c + "} " + str_matriz_H + r" \end{array}\right)$" #comando LaTeX

            plt.text(0, 1, latex_matriz_H, fontsize=14)
        
            HAMILTONIANO
            
            print("\nRepresentação do hamiltoniano de Heisenberg na base acoplada:\n")
            pprint(HAMILTONIANO(spin1,spin2))

            #FUNÇÃO DE PARTIÇÃO
            
            print("\nFunção de partição:\n")
            print("Zn =",FUNCAO_DE_PARTICAO())
            print("\n")

            #ENERGIA INTERNA REDUZIDA

            u = FUNCAO_DENSIDADE('energia_interna_reduzida')
            
            print("Energia interna reduzida:\n")
            print("u =",u)
            print("\n")
            print("J > 0 (ferromagnético):\n")
            print("T → 0: u →",LIMITE_PROPRIEDADES(['energia_interna_reduzida', u], oo, "+"))
            print("T → ∞: u →",LIMITE_PROPRIEDADES(['energia_interna_reduzida', u], 0, "+"))
            print("\n")
            print("J < 0 (antiferromagnético):\n")
            print("T → 0: u →",LIMITE_PROPRIEDADES(['energia_interna_reduzida', u], oo, "-"))
            print("T → ∞: u →",LIMITE_PROPRIEDADES(['energia_interna_reduzida', u], 0, "-"))
            print("\n")

            #ENTROPIA REDUZIDA

            s = FUNCAO_DENSIDADE('entropia_reduzida')
            
            print("Entropia reduzida:\n")
            print("s =",s)
            print("\n")
            print("J > 0 (ferromagnético):\n")
            print("T → 0: s →",LIMITE_PROPRIEDADES(['entropia_reduzida', s], oo, "+"))
            print("T → ∞: s →",LIMITE_PROPRIEDADES(['entropia_reduzida', s], 0, "+"))
            print("\n")
            print("J < 0 (antiferromagnético):\n")
            print("T → 0: s →",LIMITE_PROPRIEDADES(['entropia_reduzida', s], oo, "-"))
            print("T → ∞: s →",LIMITE_PROPRIEDADES(['entropia_reduzida', s], 0, "-"))
            print("\n")

            #ENERGIA LIVRE DE HELMHOLTZ REDUZIDA

            f = FUNCAO_DENSIDADE('energia_livre_helmholtz_reduzida')
            
            print("Energia livre de Helmholtz reduzida:\n")
            print("f =",f)
            print("\n")
            print("J > 0 (ferromagnético):\n")
            print("T → 0: f →",LIMITE_PROPRIEDADES(['energia_livre_helmholtz_reduzida', f], oo, "+"))
            print("T → ∞: f →",LIMITE_PROPRIEDADES(['energia_livre_helmholtz_reduzida', f], 0, "+"))
            print("\n")
            print("J < 0 (antiferromagnético):\n")
            print("T → 0: f →",LIMITE_PROPRIEDADES(['energia_livre_helmholtz_reduzida', f], oo, "-"))
            print("T → ∞: f →",LIMITE_PROPRIEDADES(['energia_livre_helmholtz_reduzida', f], 0, "-"))
            print("\n")

            #CALOR ESPECÍFICO

            c = FUNCAO_DENSIDADE('calor_especifico')
            
            print("Calor específico:\n")
            print("c =",c)
            print("\n")
            print("J > 0 (ferromagnético):\n")
            print("T → 0: c →",LIMITE_PROPRIEDADES(['calor_especifico', c], oo, "+"))
            print("T → ∞: c →",LIMITE_PROPRIEDADES(['calor_especifico', c], 0, "+"))
            print("\n")
            print("J < 0 (antiferromagnético):\n")
            print("T → 0: c →",LIMITE_PROPRIEDADES(['calor_especifico', c], oo, "-"))
            print("T → ∞: c →",LIMITE_PROPRIEDADES(['calor_especifico', c], 0, "-"))
            print("\n")

            #MAGNETIZAÇÃO REDUZIDA

            mz = FUNCAO_DENSIDADE('magnetizacao_reduzida')

            print("Magnetização reduzida:\n")
            print("mz =",mz)
            print("\n")

            if mz!=0:

                print("J > 0 (ferromagnético):\n")
                print("T → 0: mz →",LIMITE_PROPRIEDADES(['magnetizacao_reduzida', mz], oo, "+"))
                print("T → ∞: mz →",LIMITE_PROPRIEDADES(['magnetizacao_reduzida', mz], 0, "+"))
                print("\n")
                print("J < 0 (antiferromagnético):\n")
                print("T → 0: mz →",LIMITE_PROPRIEDADES(['magnetizacao_reduzida', mz], oo, "-"))
                print("T → ∞: mz →",LIMITE_PROPRIEDADES(['magnetizacao_reduzida', mz], 0, "-"))
                print("\n")

            SUSCEPTIBILIDADE MAGNÉTICA REDUZIDA

            χ = FUNCAO_DENSIDADE('susceptibilidade_magnetica_reduzida')

            print("Susceptibilidade magnética reduzida:\n")
            print("χ =",χ)
            print("\n")
            print("J > 0 (ferromagnético):\n")
            print("T → 0: χ →",LIMITE_PROPRIEDADES(['susceptibilidade_magnetica_reduzida', χ], oo, "+"))
            print("T → ∞: χ →",LIMITE_PROPRIEDADES(['susceptibilidade_magnetica_reduzida', χ], 0, "+"))
            print("\n")
            print("J < 0 (antiferromagnético):\n")
            print("T → 0: χ →",LIMITE_PROPRIEDADES(['susceptibilidade_magnetica_reduzida', χ], oo, "-"))
            print("T → ∞: χ →",LIMITE_PROPRIEDADES(['susceptibilidade_magnetica_reduzida', χ], 0, "-"))
            print("\n")

            plt.show()"""

class GUI:

    def __init__(self, interface):

        self.interface = interface
        
    def ConfigInterface(self):

        global canvas
        global entr_spin1
        global entr_spin2
        global entr_int_zmn
        global entr_int_dip
        global coords_checkboxes
        global val_logico_cb
        global canva_checkbox

        janela = Tk()

        fator_tela = 0.898 #Porcentagem visível da altura da tela (sem a barra de tarefas do Windows)

        larg_jan_pixels = int(fator_tela*janela.winfo_screenheight())
        
        janela.title("Cálculo de dímeros")
        janela.configure(background = '#211954')
        janela.geometry(str(larg_jan_pixels) + "x" + str(larg_jan_pixels))
        janela.resizable(True, True)

        janela.update_idletasks()

        largura_tela = janela.winfo_screenwidth()
        largura_janela = janela.winfo_width()
        altura_janela = janela.winfo_height()
        pos_x_janela = (largura_tela - largura_janela) // 2

        janela.geometry("+{}+{}".format(pos_x_janela, 0))
        
        marg_frame_input_x = 0.01 #Margem horizontal do frame dos inputs
        marg_frame_diagr_x = 0.01 #Margem horizontal do frame dos diagramas
        marg_frame_exprs_x = 0.01 #Margem horizontal do frame das expressões
        marg_frame_grafs_x = 0.01 #Margem horizontal do frame dos gráficos

        marg_inter_frams = 0.005 #Margem entre os frames
        marg_frames_y = 0.01 #Margem dos frames superior e inferior em relação à borda

        alt_frame_input = 0.065 #Altura do frame dos inputs
        alt_frame_diagr = 0.35 #Altura do frame dos diagramas
        alt_frame_exprs = 0.2 #Altura do frame das expressões
        alt_frame_grafs = 0.35 #Altura do frame dos gráficos

        marg_lbl_frame_input_y = 0.18 #Margem das labels em relação à borda superior
        marg_ent_frame_input_y = 0.15 #Margem das entradas em relação à borda superior

        lar_entradas = 0.06 #Largura das entradas
        alt_entradas = 0.7 #Altura das entradas

        font_labels = 'verdana' #Fonte das labels
        cor_labels = 'white' #Cor das labels
        tam_labels = 9 #Tamanho da fonte das labels

        pos_lbl_spin1 = 0.01 #Posição da primeira label (spin 1)

        marg_lbl_entr = 0.00 #Margem das labels em relação à respectiva entrada
        marg_entr_lbl = 0.02 #Margem entre a entrada e a label seguinte

        marg_cvcb_entr = 0.01 #margem do canva do checkbox em relação à última entrada
        rely_canva = 0.019 #posição y do canva
        marg_botao_cvcb = 0.05 #Margem do botao em relação ao último checkbox

        marg_lbl_canva_x = 10 #margem da primeira label em relação à borda esquerda
        marg_cb_canva_y = 8 #margem do checkbox em relação à borda superior do canva
        diam_checkbox = 18 #diâmetro do checkbox
        marg_cb_lbl = 10 #margem do checkbox em relação à label seguinte
        marg_lbl_cb = 0 #Margem das labels em relação aos respectivos checkboxes

        #Frames

        frame_input = Frame(janela, bd=4, bg='#040d21', highlightbackground='#2d2275', highlightthickness=2)
        frame_input.place(relx = marg_frame_input_x, rely = marg_frames_y, relwidth = 1 - 2*marg_frame_input_x, relheight = alt_frame_input)

        frame_diagr = Frame(janela, bd=4, bg='#040d21', highlightbackground='#2d2275', highlightthickness=2)
        frame_diagr.place(relx = marg_frame_diagr_x, rely = marg_frames_y + alt_frame_input + marg_inter_frams, relwidth = 1 - 2*marg_frame_input_x, relheight = alt_frame_diagr)

        frame_exprs = Frame(janela, bd=4, bg='#040d21', highlightbackground='#2d2275', highlightthickness=2)
        frame_exprs.place(relx = marg_frame_exprs_x, rely = marg_frames_y + alt_frame_input + alt_frame_diagr + 2*marg_inter_frams, relwidth = 1 - 2*marg_frame_exprs_x, relheight = alt_frame_exprs)

        frame_grafs = Frame(janela, bd=4, bg='#040d21', highlightbackground='#2d2275', highlightthickness=2)
        frame_grafs.place(relx = marg_frame_grafs_x, rely = marg_frames_y + alt_frame_input + alt_frame_diagr + alt_frame_exprs + 3*marg_inter_frams, relwidth = 1 - 2*marg_frame_grafs_x, relheight = alt_frame_grafs)

        #Labels entradas

        lbl_spin1 = Label(frame_input, text="Spin 1: ", bg='#040d21', fg=cor_labels, font=(font_labels,tam_labels,'bold'))
        lbl_spin2 = Label(frame_input, text="Spin 2: ", bg='#040d21', fg=cor_labels, font=(font_labels,tam_labels,'bold'))
        lbl_int_zmn = Label(frame_input, text="α: ", bg='#040d21', fg=cor_labels, font=(font_labels,tam_labels,'bold'))
        lbl_int_dip = Label(frame_input, text="δ: ", bg='#040d21', fg=cor_labels, font=(font_labels,tam_labels,'bold'))

        lrel_lbl_spin1 = lbl_spin1.winfo_reqwidth()/larg_jan_pixels
        lrel_lbl_spin2 = lbl_spin2.winfo_reqwidth()/larg_jan_pixels
        lrel_lbl_int_zmn = lbl_int_zmn.winfo_reqwidth()/larg_jan_pixels
        lrel_lbl_int_dip = lbl_int_dip.winfo_reqwidth()/larg_jan_pixels

        relx_lbl_spin1 = pos_lbl_spin1
        relx_lbl_spin2 = relx_lbl_spin1 + lrel_lbl_spin1 + marg_lbl_entr + lar_entradas + marg_entr_lbl
        relx_lbl_int_zmn = relx_lbl_spin2 + lrel_lbl_spin2 + marg_lbl_entr + lar_entradas + marg_entr_lbl
        relx_lbl_int_dip = relx_lbl_int_zmn + lrel_lbl_int_zmn + marg_lbl_entr + lar_entradas + marg_entr_lbl

        #Posicionando as labels 
        
        lbl_spin1.place(relx = relx_lbl_spin1, rely = marg_lbl_frame_input_y)
        lbl_spin2.place(relx = relx_lbl_spin2, rely = marg_lbl_frame_input_y)
        lbl_int_zmn.place(relx = relx_lbl_int_zmn, rely = marg_lbl_frame_input_y)
        lbl_int_dip.place(relx = relx_lbl_int_dip, rely = marg_lbl_frame_input_y)

        #Entradas

        relx_entr_spin1 = relx_lbl_spin1 + lrel_lbl_spin1 + + marg_lbl_entr
        relx_entr_spin2 = relx_lbl_spin2 + lrel_lbl_spin2 + marg_lbl_entr
        relx_entr_int_zmn = relx_lbl_int_zmn + lrel_lbl_int_zmn + marg_lbl_entr
        relx_entr_int_dip = relx_lbl_int_dip + lrel_lbl_int_dip + marg_lbl_entr

        entr_spin1 = Entry(frame_input)
        entr_spin1.place(relx = relx_entr_spin1, rely = marg_ent_frame_input_y, relwidth = lar_entradas, relheight = alt_entradas)

        entr_spin2 = Entry(frame_input)
        entr_spin2.place(relx = relx_entr_spin2, rely = marg_ent_frame_input_y, relwidth = lar_entradas, relheight = alt_entradas)

        entr_int_zmn = Entry(frame_input)
        entr_int_zmn.place(relx = relx_entr_int_zmn, rely = marg_ent_frame_input_y, relwidth = lar_entradas, relheight = alt_entradas)

        entr_int_dip = Entry(frame_input)
        entr_int_dip.place(relx = relx_entr_int_dip, rely = marg_ent_frame_input_y, relwidth = lar_entradas, relheight = alt_entradas)

        #Checkboxes e labels

        larg_canva_cb = 50
        alt_canva_cb = 50

        canva_checkbox = Canvas(janela, width = larg_canva_cb, height = alt_canva_cb, bg='#040d21', highlightthickness = 0)

        lbl_J_pos = Label(canva_checkbox, text="J > 0: ", bg='#040d21', fg=cor_labels, font=(font_labels,tam_labels,'bold'), width=0)
        lbl_J_neg = Label(canva_checkbox, text="J < 0: ", bg='#040d21', fg=cor_labels, font=(font_labels,tam_labels,'bold'))

        larg_J_pos = lbl_J_pos.winfo_reqwidth()
        larg_J_neg = lbl_J_neg.winfo_reqwidth()

        # relx_lbl_J_pos = relx_lbl_int_dip + lrel_lbl_int_zmn + marg_lbl_entr + lar_entradas + marg_entr_lbl
        # relx_lbl_J_neg = relx_lbl_J_pos + lrel_lbl_J_pos + marg_lbl_entr + lar_entradas + marg_entr_lbl

        larg_canva_cb = 2*(marg_lbl_canva_x + diam_checkbox + marg_lbl_cb) + larg_J_pos + larg_J_neg + marg_cb_lbl #Largura do canva
        alt_canva_cb = 2*marg_cb_canva_y + diam_checkbox #Altura do canva
        relx_canva_cb = relx_entr_int_dip + lar_entradas + marg_cvcb_entr #poição relativa x do canva
        
        lbl_J_pos.place(relx = marg_lbl_canva_x/larg_canva_cb, rely = 0.20)
        lbl_J_neg.place(relx = 1 - (marg_lbl_canva_x + diam_checkbox + marg_lbl_cb + larg_J_neg)/larg_canva_cb, rely = 0.20)
        
        canva_checkbox.config(width = larg_canva_cb, height = alt_canva_cb)
        canva_checkbox.place(relx = relx_canva_cb, rely = rely_canva)

        posx1_checkbox1 = marg_lbl_canva_x + larg_J_pos + marg_lbl_cb  #coordenada x1 do checkbox 1
        posx2_checkbox1 = posx1_checkbox1 + diam_checkbox #coordenada x2 do checkbox 1
        posy1_checkbox1 = marg_cb_canva_y #coordenada y1 do checkbox 1
        posy2_checkbox1 = posy1_checkbox1 + diam_checkbox #coordenada y2 do checkbox 1

        posx1_checkbox2 = posx2_checkbox1 + marg_cb_lbl + larg_J_neg + marg_lbl_cb #coordenada x1 do checkbox 2
        posx2_checkbox2 = posx1_checkbox2 + diam_checkbox #coordenada x2 do checkbox 2
        posy1_checkbox2 = posy1_checkbox1 #coordenada y1 do checkbox 2
        posy2_checkbox2 = posy2_checkbox1 #coordenada y2 do checkbox 2

        coords_checkboxes = [(posx1_checkbox1, posy1_checkbox1, posx2_checkbox1, posy2_checkbox1), (posx1_checkbox2, posy1_checkbox2, posx2_checkbox2, posy2_checkbox2)]

        #Labels checkbox 

        val_logico_cb = [False, False]

        canva_checkbox.bind("<Button-1>", SelecionarCB())

        self.MarcarCB()

        #Botões

        relx_bot = relx_canva_cb + larg_canva_cb/largura_janela + marg_botao_cvcb

        bt_gerar = Button(frame_input, text="Calcular", bd=3, bg='white', fg='black', font=('verdana',8,'bold'), command=Plotagem('plot').Diagramas)
        bt_gerar.place(relx = relx_bot, rely = marg_lbl_frame_input_y, relwidth=0.1, relheight=0.7)

        canvas = FigureCanvasTkAgg(plt.gcf(), master=frame_diagr)
        canvas.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)

        janela.mainloop()

def SelecionarCB(evento): #Essa função permite que a seleção do checkbox seja feita com o mouse

        x, y = evento.x, evento.y #capturando as coordenadas do botão esquerdo do mouse ao ser pressionado

        for i, (x0, y0, x1, y1) in enumerate(coords_checkboxes): 

            if x0 <= x <= x1 and y0 <= y <= y1 and val_logico_cb[i] == False: #se as coordenadas do botão do mouse estiver sobre o checkbox e se o valor lógico dele for falso

                val_logico_cb[i] = True #ele muda para verdadeiro
                val_logico_cb[i-1] = False #o outro checkbox muda para falso

                MarcarCB() #e a marcação no interior do checkbox aparece

def MarcarCB(): #Essa função cria a marcação no interior do checkbox quando ele é selecionado

    canva_checkbox.delete("all") #limpando o canva dos checkboxes

    for i, (valor_logico, (x0, y0, x1, y1)) in enumerate(zip(val_logico_cb, coords_checkboxes)):

        canva_checkbox.create_oval(x0, y0, x1, y1, outline="black", width=2, fill="green" if valor_logico else "white") #Criando o círculo dos checkboxes

        if valor_logico: #se o valor lógico de um checkbox for TRUE,

            #as coordenadas do centro do círculo são calculadas

            center_x = (x0 + x1) / 2 
            center_y = (y0 + y1) / 2

            canva_checkbox.create_oval(center_x - 5, center_y - 5, center_x + 5, center_y + 5, outline="black", width=0, fill="black") #e o círculo interno é criado com uma margem especificada

interface = GUI('USUARIO').ConfigInterface()