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
from matplotlib.figure import Figure

#Criando símbolos para parâmetros e variáveis
#testeteste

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
α = Symbol('D', real=True, constant=True, positive=True) #Constante auxiliar não positiva para cálculo de limite

ℏ = 1  #Constante reduzida de Planck

rcParams['text.usetex'] = True
plot_inicio = False

#Escopo do programa

class Sistema:

    def __init__(self, conj_spins, sinal_J, int_inter_abs):

        self.spins = conj_spins
        self.sinal_J = sinal_J
        self.int_inter_abs = int_inter_abs
        self.Numinter = len(self.int_inter_abs)
        self.lista_propriedades = ['Energia interna', 'Entropia', 'Energia livre de Helmholtz', 'Calor especifico', 'Magnetização', 
                          'Susceptibilidade magnética']

    def Hamiltoniano(self, formato): #ESSA FUNÇÃO CALCULA O HAMILTONIANO DO SISTEMA NA BASE ACOPLADA

        self.formato = formato 

        #Variáveis globais

        global ba_sistema
        global Sz_ba
        global dim_spin1
        global dim_spin2
        global J

        #Criando as bases locais dos spins e a base acoplada para descrição do sistema

        bl_spin1 = Descrição('local', [self.spins[0]]) #base local {|s1,m1>} do spin 1
        bl_spin2 = Descrição('local', [self.spins[1]]) #base local {|s2,m2>} do spin 2
        ba_sistema = Descrição('acoplada', [self.spins[0], self.spins[1]]) #base acoplada {|s,m>} do sistema 

        #Construindo a representação dos operadores de spin na base produto tensorial {|s1,m1>⊗|s2,m2>} e na base acoplada {|s,m>}

        dim_spin1 = bl_spin1.dim_spins #Dimensão do espaço do spin 1
        dim_spin2 = bl_spin2.dim_spins #Dimensão do espaço do spin 2

        S1z_bl = TensorProduct(bl_spin1.RepMatricial('Sz'), eye(dim_spin2)) #componente z de S1 na base local
        S2z_bl = TensorProduct(eye(dim_spin1),bl_spin2.RepMatricial('Sz')) #componente z de S2 na base local
        S1p_bl = TensorProduct(bl_spin1.RepMatricial('S+'), eye(dim_spin2)) #operador de levantamento do spin 1 na base local
        S2p_bl = TensorProduct(eye(dim_spin1), bl_spin2.RepMatricial('S+')) #operador de levantamento do spin 2 na base local
        S1n_bl = TensorProduct(bl_spin1.RepMatricial('S-'), eye(dim_spin2)) #operador de abaixamento do spin 1 na base local
        S2n_bl = TensorProduct(eye(dim_spin1), bl_spin2.RepMatricial('S-')) #operador de abaixamento do spin 2 na base local
        S1x_bl = Rational(1,2)*(S1p_bl + S1n_bl) #componente x de S1 na base local
        S2x_bl = Rational(1,2)*(S2p_bl + S2n_bl) #componente x de S2 na base local
        S1y_bl = -I*Rational(1,2)*(S1p_bl - S1n_bl) #componente y de S1 na base local
        S2y_bl = -I*Rational(1,2)*(S2p_bl - S2n_bl) #componente y de S2 na base local
        Sz_ba = ba_sistema.RepMatricial('Sz')

        #Combinando as componentes dos spins

        prod_comp_z = S1z_bl*S2z_bl #produto das componentes z
        prod_desenv = S1x_bl*S2x_bl + S1y_bl*S2y_bl + prod_comp_z #desenvolvimento do produto S1*S2 

        #Fazendo a transformação dos operadores para a base acoplada

        transf_bl_ba = Transformação([('local', [bl_spin1.Estados(), bl_spin2.Estados()]), ('acoplada', ba_sistema.Estados())])

        prod_comp_z_ba = transf_bl_ba.OpBaseFinal(prod_comp_z) #Diagonalizando o produto S1z*S2z 
        comb_ops_ba = transf_bl_ba.OpBaseFinal(prod_desenv) #Diagonalizando o produto S1*S2

        #Hamiltoniano das interações

        J = Symbol('J', constant=True,  positive=self.sinal_J=='+') #Constante de acoplamento magnético

        H_hei = -int(self.sinal_J + '1')*abs(J)*comb_ops_ba #Hamiltoniano de Heisenberg
        H_zmn = self.int_inter_abs[0]*abs(J)*Sz_ba #Hamiltoniano de Zeeman
        H_dip = self.int_inter_abs[1]*abs(J)*(prod_comp_z_ba - smp.Rational(1,3)*comb_ops_ba) #Hamiltoniano dipolar axial

        #Hamiltoniano total:

        if self.formato == 'lista': H_total = [H_hei, H_zmn, H_dip]
        else: H_total = H_hei + H_zmn + H_dip

        return H_total
    
    def FunçãoDePartição(self): #ESSA FUNÇÃO CALCULA A FUNÇÃO DE PARTIÇÃO DO SISTEMA A PARTIR DO HAMILTONIANO
        
        global exp_H

        exp_H = exp(-β*self.Hamiltoniano('matriz')) #Matriz exponencial do Hamiltoniano
        Z = exp_H.trace() #Calculando o traço da matriz exponencial -β*HAMILTONIANO()

        return Z

    def Propriedades(self, funcao): #ESSA FUNÇÃO CALCULA AS FUNÇÕES DENSIDADES TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO
 
        #Funções termodinâmicas e magnéticas

        if funcao == self.lista_propriedades[0]: f = simplify(-diff(ln(self.FunçãoDePartição()),β))

        elif funcao == self.lista_propriedades[1]: f = simplify(k*(-β*diff(ln(self.FunçãoDePartição()),β) + ln(self.FunçãoDePartição())))

        elif funcao == self.lista_propriedades[2]: f = -ln(self.FunçãoDePartição())/β

        elif funcao == self.lista_propriedades[3]: f = simplify((k*β**2)*diff(ln(self.FunçãoDePartição()),β,2))
        
        elif funcao == self.lista_propriedades[4]:

            prod_Sz_exp = Sz_ba*exp_H
            f = -g*μB*prod_Sz_exp.trace()
        
        else:

            S2_ba = ba_sistema.RepMatricial('Sq') #operador S2 na base acoplada
            S_total = (S2_ba + Rational(1,4)*eye(dim_spin1*dim_spin2))**Rational(1,2) - Rational(1,2)*eye(dim_spin1*dim_spin2) #Matriz spin total
            comb_S2_exp = (2*S_total + eye(dim_spin1*dim_spin2))*S2_ba*exp_H #expressão combinada de S2_ba e de exp_H
            f = smp.Rational(1,3)*(g*μB)**2*β*comb_S2_exp.trace()/self.FunçãoDePartição()
        
        return f
        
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
        self.dim_spins = sum([2*spin + 1 for spin in self.lista_spins])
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

        self.dado = dado
        self.est = estado
        dado_spin = (int(not self.dados.index(self.dado))*self.est.j + self.dados.index(self.dado)*self.est.m)*ℏ

        return dado_spin
    
    def Autovalor(self, operador, estado):

        self.op = operador
        self.est = estado
        self.dados = ['momento_angular', 'projeção_z']
        bool1 = operador not in self.obs_comp
        bool2 = operador=='Sz'
        bool3 = '-' in operador
        auto_valor = (sum([(-1)**j*prod([self.DadoSpin(self.dados[int(bool2) + j], self.est) + i*(-1)**(int(bool3)*j) for i in range(2-int(bool2))]) 
                    for j in range(int(bool1)+1)]))**Rational(1 - int(bool1)/2)
        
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

class Resultados:

    def __init__(self, sistema):

        self.sistema = sistema
        self.lista_resultados = [['Hamiltoniano', 'Diagrama de energias'], ['Equações'], ['Gráficos']]

    def DadosSistema(self):

        inters = [bool(self.sistema.int_inter_abs[0]), bool(self.sistema.int_inter_abs[1])]
        H_inters = self.sistema.Hamiltoniano('lista')

        #Fazendo todas combinações possíveis das interações
        
        H_hei = H_inters[0]
        H_hei_zmn = H_inters[0] + H_inters[1]
        H_hei_dip = H_inters[0] + H_inters[2]
        H_hei_dip_zmn = H_inters[0] + H_inters[1] + H_inters[2]

        #Extraindo a diagonal principal das matrizes das interações em valores absolutos 

        diag_H_hei = list(H_hei.diagonal()/abs(J)) #Diagonal principal hamiltoniano de Heisenberg
        diag_H_hei_zmn = list(H_hei_zmn.diagonal()/abs(J)) #Diagonal principal hamiltoniano de Heisenberg + Zeeman
        diag_H_hei_dip = list(H_hei_dip.diagonal()/abs(J)) #Diagonal principal hamiltoniano de Heisenberg + Dipolar
        diag_H_hei_dip_zmn = list(H_hei_dip_zmn.diagonal()/abs(J)) #Diagonal principal hamiltoniano de Heisenberg + Dipolar + Zeeman

        self.lista_combs_inters = [diag_H_hei, diag_H_hei_zmn, diag_H_hei_dip, diag_H_hei_dip_zmn]

        #Construindo a matriz das diagonais

        if inters == [False, False]: self.energ_comb_inter = [diag_H_hei]
        elif inters == [True, False]: self.energ_comb_inter = [diag_H_hei, diag_H_hei_zmn]
        elif inters == [False, True]: self.energ_comb_inter = [diag_H_hei, diag_H_hei_dip]
        else: self.energ_comb_inter = [diag_H_hei, diag_H_hei_dip, diag_H_hei_dip_zmn]

        self.lista_energias = [energia for energias_inter in self.energ_comb_inter for energia in energias_inter]

        #Fazendo a contagem dos elementos das diagonais

        self.niv_deg_inter = [list(Counter(sorted(energias_inter)).items()) for energias_inter in self.energ_comb_inter]

    def AjusteDiag(self): 

        #Parâmetros de ajuste do diagrama

        self.min_x, self.max_x = 0, 10 #Limites de plotagem para o eixo x

        self.fator_ajuste = 1.3 #Fator de ajuste de expansão vertical

        self.min_energia = float(min(self.lista_energias))*self.fator_ajuste #Mínimo de energia
        self.max_energia = float(max(self.lista_energias))*self.fator_ajuste #Máximo de energia

        self.dif_x = self.max_x - self.min_x
        self.dif_energia = self.max_energia - self.min_energia

        #Largura das colunas

        self.larg_colunas = [0.27*self.dif_x, #uma interação
                        0.25*self.dif_x, #duas interações
                        0.23*self.dif_x] #três interações
        
        #Espaçamento entre as colunas 
        
        self.esp_colunas = [0.00*self.dif_x, #uma interação
                       0.15*self.dif_x, #duas interações
                       0.10*self.dif_x] #três interações

        #largura relativa da linha dos níveis de energia

        self.larg_linha_nivel = [0.9*self.larg_colunas[0], #uma interação
                            0.9*self.larg_colunas[1], #duas interações
                            0.9*self.larg_colunas[2]] #três interações
        
        #largura da linha tracejada entre as colunas

        self.larg_linha_trac = [0.0, #uma interação
                           0.5*self.esp_colunas[1], #duas interações
                           0.7*self.esp_colunas[2]] #três interações

        self.cor_linha_trac = '#858585' #cor da linha tracejada

        #Cor das linhas de nível

        self.cor_linha_niveis = ['#bff4ff',
                            '#ffbfbf',
                            '#bfffc2']

        #Tamanho da fonte das linhas de nível

        self.tam_txt_nvl = [15, #Heisenberg
                       10, #Heisenberg + Zeeman ou Heisenberg + Dipolar
                       5] #Heisenberg + Dipolar + Zeeman

        #Margem do texto em relação às linhas de nível

        self.marg_texto_nivel = [0.08*self.dif_energia, #Heisenberg
                            0.07*self.dif_energia, #Heisenberg + Zeeman ou Heisenberg + Dipolar
                            0.06*self.dif_energia] #Tamanho da fonte (Heisenberg + Dipolar + Zeeman

        #Legenda das colunas

        self.legenda = ["H", #Heisenberg
                   "H + Z", #Heisenberg + Zeeman
                   "H + D", #Heisenberg + Dipolar
                   "H + D + Z"] #Heisenberg + Dipolar + Zeeman

        #Tamanho da fonte

        self.tam_leg_cols = [10, #1 interação
                        10, #2 interações
                        10] #Todas interações
        
        self.rely_leg_cols = 0.05 #Posição relativa y das legendas

        self.marg_hori_diag = 0.00
        self.marg_base_diag = 0.10
        self.marg_topo_diag = 0.05

        self.cor_texto_diagrama = 'white' #cor do texto

        #Caso houver APENAS Heisenberg, APENAS os níveis de energia dele são plotados

    def AjusteGraf(self):

        self.marg_hori_graf = 0.3
        self.marg_base_graf = 0.1
        self.marg_topo_graf = 0.1
        self.cor_curva_graf = 'yellow'

    def LinhasNíveis(self):

        global fig1

        fig1 = Figure(figsize=(1, 1), dpi=100)
        fig1.subplots_adjust(left=self.marg_hori_diag, right=1-self.marg_hori_diag, top=1-self.marg_topo_diag, 
                             bottom=self.marg_base_diag)
        fig1.set_facecolor(cor_frames)

        self.ax1 = fig1.add_subplot(111)
        self.ax1.axis('off') #Desativando eixos
        self.ax1.set_xlim(self.min_x, self.max_x)
        self.ax1.set_ylim(self.min_energia, self.max_energia)
        
        num_inter = len(self.niv_deg_inter)

        for col in self.niv_deg_inter:

            x_inicial = (self.min_x + self.max_x + (2*self.niv_deg_inter.index(col)-num_inter)*self.larg_colunas[num_inter-1] + 
                        (2*self.niv_deg_inter.index(col) - num_inter + 1)*self.esp_colunas[num_inter - 1])/2
            x_final = x_inicial + self.larg_colunas[num_inter - 1]
            relx_leg_col = (x_inicial + x_final)/(2*self.dif_x)
            
            for niv in col:

                nivel_coords_x = [x_inicial, x_final]
                nivel_coords_y = [niv[0], niv[0]]

                str_latex_nivel = self.TextoDiagrama(col, niv)

                self.ax1.plot(nivel_coords_x, nivel_coords_y, marker = None, color = self.cor_linha_niveis[self.niv_deg_inter.index(col)], linewidth = 
                              self.larg_linha_nivel[num_inter - 1])
                self.ax1.text((x_inicial+x_final)/2, niv[0] + self.marg_texto_nivel[num_inter-1], str_latex_nivel, 
                              fontsize=self.tam_txt_nvl[num_inter - 1],fontweight='bold', color = self.cor_texto_diagrama, 
                              ha='center', va='center')

            self.ax1.text(relx_leg_col, self.rely_leg_cols, self.legenda[self.lista_combs_inters.index(self.energ_comb_inter[self.niv_deg_inter.index(col)])], fontsize = 
                     self.tam_leg_cols[num_inter - 1], fontweight='bold', color = self.cor_texto_diagrama, ha='center', va='center', 
                     transform=fig1.transFigure)

    def LinhasTracejadas(self):

        num_inter = len(self.niv_deg_inter)

        for col in range(num_inter - 1):

            linha1_x_inicial = (self.min_x + self.max_x + (2*col - num_inter)*self.larg_colunas[num_inter - 1] + 
                                (2*col - num_inter + 1)*self.esp_colunas[num_inter - 1])/2 + self.larg_colunas[num_inter - 1]
            linha1_x_final = linha1_x_inicial + self.esp_colunas[num_inter - 1]/2
            linha2_x_inicial = linha1_x_final
            linha2_x_final = linha2_x_inicial + self.esp_colunas[num_inter - 1]/2

            for lin in range(len(self.lista_combs_inters[0])):

                linha1_coord_x = [linha1_x_inicial, linha1_x_final]
                linha1_coord_y = [self.energ_comb_inter[col][lin], self.energ_comb_inter[col+1][lin]]
                linha2_coord_x = [linha2_x_inicial, linha2_x_final]
                linha2_coord_y = [self.energ_comb_inter[col+1][lin], self.energ_comb_inter[col+1][lin]]

                self.ax1.plot(linha1_coord_x, linha1_coord_y, linha2_coord_x, linha2_coord_y, marker = None, 
                              color = self.cor_linha_trac, linestyle='--', linewidth = self.larg_linha_trac
                              [num_inter - 1])

    def TextoDiagrama(self, lista_nvl_inter, niv_energia):

        self.lista_nvl_inter = lista_nvl_inter
        self.niv_energia = niv_energia
        str_latex_kets = ""
        str_energia = str(niv_energia[0]) #formatando o valor da energia numa string

        if str_energia[0]=='-': sinal_energia = "-" #Se o primeiro caractere da string for o sinal negativo, ele é guardado
        else: #Caso contrário,
            
            str_energia = "+" + str_energia #é somado um sinal positivo no início da string
            sinal_energia = "" #e a variável sinal_termo assume um valor vazio

        if self.sistema.sinal_J == '+': str_J = "J"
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

        str_latex_energia = "$E_" + str(self.lista_nvl_inter.index(self.niv_energia) + 1) + " = " + sinal_energia + str_latex_energia + "$"

        #Construindo a lista de estados da base acoplada

        estados_ba = Descrição('acoplada', self.sistema.spins).Estados()
        indices_ests = [dado[0] for dado in list(enumerate(self.energ_comb_inter[self.niv_deg_inter.index(self.lista_nvl_inter)])) 
                       if dado[1]==self.niv_energia[0]]

        for ind_est in indices_ests:

            estado = str(estados_ba[ind_est])
            ket = r"$\left" + estado[0:-1] + r"\right\rangle$"
            str_latex_kets = str_latex_kets + ', ' + ket

        #texto_nivel = texto_nivel[1:]
        str_latex_nivel = r"\bf{" + str_latex_energia + "; " + str_latex_kets[1:] + "}"

        return str_latex_nivel
    
    def Diagrama(self, dado):

        self.dado = dado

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

        if self.dado == self.lista_resultados[0][1]:

            self.DadosSistema()
            self.AjusteDiag()
            self.LinhasNíveis()
            self.LinhasTracejadas()

    def Grafico(self, funcao): #Essa função plota os gráficos das quantidades magnéticas e termodinâmicas do sistema

        global fig2
        global plot_inicio

        plot_inicio = True

        self.AjusteGraf()

        fig2 = Figure(figsize=(1, 1), dpi=100)
        fig2.subplots_adjust(left=self.marg_hori_graf, right=1-self.marg_hori_graf, top=1-self.marg_topo_graf, 
                             bottom=self.marg_base_graf)
        fig2.set_facecolor('black')

        ax2 = fig2.add_subplot(111)
        ax2.spines['bottom'].set_color('white')
        ax2.spines['top'].set_color('white') 
        ax2.spines['right'].set_color('white')
        ax2.spines['left'].set_color('white')
        ax2.tick_params(axis='x', colors='white')
        ax2.tick_params(axis='y', colors='white')
        ax2.set_facecolor('black')

        self.func = funcao
        self.f = self.sistema.Propriedades(self.func)
        self.f = self.f.subs(k,1).subs(J,1).subs(g,1).subs(μB,1)
        X = [x for x in np.arange(0.1,101)]
        F = [float(self.f.subs(β, x)) for x in X]
        ax2.set_xlim(0,100)
        if self.f == 0: ax2.set_ylim(0, 1)
        else: ax2.set_ylim(min(F), max(F))
        ax2.plot(X, F, color=self.cor_curva_graf)

class Interface:

    def __init__(self, interface):

        self.interface = interface
        
    def ConfigInterface(self):

        global coords_checkboxes
        global canva_checkbox
        global canva_setas_grafs
        global cor_frames
        global seta_esq_graf
        global seta_dir_graf
        global alt_bsetas
        global lbl_tit_graf
        global lrel_lbl_graf
        global larg_canva_bs
        global rely_tit_graf
        global canva_setas_diagr
        global seta_esq_diag
        global seta_dir_diag
        global lbl_tit_diag
        global lrel_lbl_diag
        global rely_tit_diag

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
        
        marg_frames = 0.01 #Margem horizontal do frames

        marg_inter_frams = 0.002 #Margem entre os frames
        marg_frames_y = 0.01 #Margem dos frames superior e inferior em relação à borda

        alt_frame_input = 0.060 #Altura do frame dos inputs
        alt_frame_diagr = 0.340 #Altura do frame dos diagramas
        alt_frame_exprs = 0.152 #Altura do frame das expressões
        alt_frame_setas = 0.040 #Altura do frame do controle dos gráficos
        alt_frame_grafs = 0.340 #Altura do frame dos gráficos

        cor_frames = '#000000'
        cor_borda_frames = '#2d2275'

        marg_lbl_frame_input_y = 0.18 #Margem das labels em relação à borda superior
        marg_ent_frame_input_y = 0.15 #Margem das entradas em relação à borda superior

        lar_entradas = 0.06 #Largura das entradas
        alt_entradas = 0.7 #Altura das entradas

        font_labels = 'verdana' #Fonte das labels
        cor_labels = 'white' #Cor das labels
        tam_labels = 9 #Tamanho da fonte das labels

        relx_lbl_spin1 = 0.01 #Posição da primeira label (spin 1)

        marg_lbl_entr = 0.00 #Margem das labels em relação à respectiva entrada
        marg_entr_lbl = 0.02 #Margem entre a entrada e a label seguinte

        marg_cvcb_entr = 0.01 #margem do canva do checkbox em relação à última entrada
        rely_canva = 0.0153 #posição y do canva
        marg_botao_cb = 0.05 #Margem do botao em relação ao último checkbox

        marg_lbl_canva_x = 10 #margem da primeira label em relação à borda esquerda
        marg_cb_canva_y = 8 #margem do checkbox em relação à borda superior do canva
        diam_checkbox = 18 #diâmetro do checkbox
        marg_cb_lbl = 10 #margem do checkbox em relação à label seguinte
        marg_lbl_cb = 0 #Margem das labels em relação aos respectivos checkboxes

        alt_bsetas = 17
        marg_bsetas = 220
        rely_tit_graf = -0.1
        rely_tit_diag = -0.1
        rely_canva_bs = -0.04

        cor_setas = 'white'

        #Frames

        frame_input = Frame(janela, bd=4, bg=cor_frames, highlightbackground=cor_borda_frames, highlightthickness=2)
        frame_input.place(relx = marg_frames, rely = marg_frames_y, relwidth = 1 - 2*marg_frames, relheight = alt_frame_input)

        frame_cdiag = Frame(janela, bd=4, bg=cor_frames, highlightbackground=cor_borda_frames, highlightthickness=2)
        frame_cdiag.place(relx = marg_frames, rely = marg_frames_y + alt_frame_input + marg_inter_frams, relwidth = 1 - 
                          2*marg_frames, relheight = alt_frame_setas)

        self.frame_diagr = Frame(janela, bd=4, bg=cor_frames, highlightbackground=cor_borda_frames, highlightthickness=2)
        self.frame_diagr.place(relx = marg_frames, rely = marg_frames_y + alt_frame_input + alt_frame_setas + 2*marg_inter_frams, 
                          relwidth = 1 - 2*marg_frames, relheight = alt_frame_diagr)

        frame_cgraf = Frame(janela, bd=4, bg=cor_frames, highlightbackground=cor_borda_frames, highlightthickness=2)
        frame_cgraf.place(relx = marg_frames, rely = marg_frames_y + alt_frame_input + alt_frame_setas + alt_frame_diagr + 
                          3*marg_inter_frams, relwidth = 1 - 2*marg_frames, relheight = alt_frame_setas)

        frame_exprs = Frame(janela, bd=4, bg=cor_frames, highlightbackground=cor_borda_frames, highlightthickness=2)
        frame_exprs.place(relx = marg_frames, rely = marg_frames_y + alt_frame_input + 2*alt_frame_setas + alt_frame_diagr + 
                          4*marg_inter_frams, relwidth = 1 - 2*marg_frames, relheight = alt_frame_exprs)

        self.frame_grafs = Frame(janela, bd=4, bg=cor_frames, highlightbackground=cor_borda_frames, highlightthickness=2)
        self.frame_grafs.place(relx = marg_frames, rely = marg_frames_y + alt_frame_input + 2*alt_frame_setas + alt_frame_diagr + 
                          alt_frame_exprs + 5*marg_inter_frams, relwidth = 1 - 2*marg_frames, relheight = alt_frame_grafs)
        
        #Labels entradas

        lbl_spin1 = Label(frame_input, text="Spin 1: ", bg=cor_frames, fg=cor_labels, font=(font_labels,tam_labels,'bold'))
        lbl_spin2 = Label(frame_input, text="Spin 2: ", bg=cor_frames, fg=cor_labels, font=(font_labels,tam_labels,'bold'))
        lbl_int_zmn = Label(frame_input, text="α: ", bg=cor_frames, fg=cor_labels, font=(font_labels,tam_labels,'bold'))
        lbl_int_dip = Label(frame_input, text="δ: ", bg=cor_frames, fg=cor_labels, font=(font_labels,tam_labels,'bold'))

        lrel_lbl_spin1 = lbl_spin1.winfo_reqwidth()/larg_jan_pixels
        lrel_lbl_spin2 = lbl_spin2.winfo_reqwidth()/larg_jan_pixels
        lrel_lbl_int_zmn = lbl_int_zmn.winfo_reqwidth()/larg_jan_pixels
        lrel_lbl_int_dip = lbl_int_dip.winfo_reqwidth()/larg_jan_pixels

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

        self.entr_spin1 = Entry(frame_input)
        self.entr_spin1.place(relx = relx_entr_spin1, rely = marg_ent_frame_input_y, relwidth = lar_entradas, relheight = alt_entradas)

        self.entr_spin2 = Entry(frame_input)
        self.entr_spin2.place(relx = relx_entr_spin2, rely = marg_ent_frame_input_y, relwidth = lar_entradas, relheight = alt_entradas)

        self.entr_int_zmn = Entry(frame_input)
        self.entr_int_zmn.place(relx = relx_entr_int_zmn, rely = marg_ent_frame_input_y, relwidth = lar_entradas, relheight = alt_entradas)

        self.entr_int_dip = Entry(frame_input)
        self.entr_int_dip.place(relx = relx_entr_int_dip, rely = marg_ent_frame_input_y, relwidth = lar_entradas, relheight = alt_entradas)

        #Checkboxes e labels

        canva_checkbox = Canvas(janela, width = 50, height = 50, bg=cor_frames, highlightthickness = 0)

        lbl_J_pos = Label(canva_checkbox, text="J > 0: ", bg=cor_frames, fg=cor_labels, font=(font_labels,tam_labels,'bold'))
        lbl_J_neg = Label(canva_checkbox, text="J < 0: ", bg=cor_frames, fg=cor_labels, font=(font_labels,tam_labels,'bold'))

        larg_J_pos = lbl_J_pos.winfo_reqwidth()
        larg_J_neg = lbl_J_neg.winfo_reqwidth()

        # relx_lbl_J_pos = relx_lbl_int_dip + lrel_lbl_int_zmn + marg_lbl_entr + lar_entradas + marg_entr_lbl
        # relx_lbl_J_neg = relx_lbl_J_pos + lrel_lbl_J_pos + marg_lbl_entr + lar_entradas + marg_entr_lbl

        larg_canva_cb = 2*(marg_lbl_canva_x + diam_checkbox + marg_lbl_cb) + larg_J_pos + larg_J_neg + marg_cb_lbl #Largura do canva
        alt_canva_cb = 2*marg_cb_canva_y + diam_checkbox #Altura do canva
        relx_canva_cb = relx_entr_int_dip + lar_entradas + marg_cvcb_entr #posição relativa x do canva
        
        lbl_J_pos.place(relx = marg_lbl_canva_x/larg_canva_cb, rely = 0.20)
        lbl_J_neg.place(relx = 1 - (marg_lbl_canva_x + diam_checkbox + marg_lbl_cb + larg_J_neg)/larg_canva_cb, rely = 0.20)
        
        canva_checkbox.config(width = larg_canva_cb, height = alt_canva_cb) #Alterando as dimensões do canva checkbox após ser criado
        canva_checkbox.place(relx = relx_canva_cb, rely = rely_canva) #Posicionando o canva checkbox na janela

        x_esq_1, y_esq_1  = marg_lbl_canva_x + larg_J_pos + marg_lbl_cb, marg_cb_canva_y #coordenadas do ponto esquerdo do checkbox 1
        x_dir_1, y_dir_1 = x_esq_1 + diam_checkbox, y_esq_1 + diam_checkbox #coordenadas do ponto direito do checkbox 1 

        x_esq_2, y_esq_2 = x_dir_1 + marg_cb_lbl + larg_J_neg + marg_lbl_cb, y_esq_1 #coordenadas do ponto esquerdo checkbox 2
        x_dir_2, y_dir_2 = x_esq_2 + diam_checkbox, y_dir_1 #coordenadas do ponto direito do checkbox 2

        coords_checkboxes = [(x_esq_1, y_esq_1, x_dir_1, y_dir_1), (x_esq_2, y_esq_2, x_dir_2, y_dir_2)]

        #Labels checkbox 

        self.val_logico_cb = [False, False]

        canva_checkbox.bind("<Button-1>", self.SelecionarCB)

        self.MarcarCB()

        #Botão input

        relx_bot = relx_canva_cb + larg_canva_cb/largura_janela + marg_botao_cb

        bt_gerar = Button(frame_input, text="Calcular", bd=3, bg='white', fg='black', font=('verdana',8,'bold'), 
                          command=self.Input)
        
        bt_gerar.place(relx = relx_bot, rely = marg_lbl_frame_input_y, relwidth=0.1, relheight=0.7)

        #Botões setas

        canva_setas_grafs = Canvas(frame_cgraf, width = 200, height = alt_bsetas, bg=cor_frames, highlightthickness = 0)
        canva_setas_diagr = Canvas(frame_cdiag, width = 200, height = alt_bsetas, bg=cor_frames, highlightthickness = 0)

        lbl_tit_graf = Label(canva_setas_grafs, text = '', bg=cor_frames, fg=cor_labels, 
                       font=(font_labels,tam_labels,'bold'))
        lbl_tit_diag = Label(canva_setas_diagr, text = '', bg=cor_frames, fg=cor_labels, 
                       font=(font_labels,tam_labels,'bold'))
        
        larg_bseta = ((3**1/2)/2)*alt_bsetas
        larg_canva_bs = 2*larg_bseta + marg_bsetas
        lrel_canva_bs = larg_canva_bs/larg_jan_pixels
        relx_canva_bs = (1 - lrel_canva_bs)/2

        lrel_lbl_graf = lbl_tit_graf.winfo_reqwidth()/larg_canva_bs
        lrel_lbl_diag = lbl_tit_diag.winfo_reqwidth()/larg_canva_bs

        canva_setas_grafs.config(width = larg_canva_bs)
        canva_setas_diagr.config(width = larg_canva_bs)

        canva_setas_grafs.place(relx = relx_canva_bs, rely = rely_canva_bs)
        canva_setas_diagr.place(relx = relx_canva_bs, rely = rely_canva_bs)

        lbl_tit_graf.place(relx = (1 - lrel_lbl_graf)/2, rely = rely_tit_graf)
        lbl_tit_diag.place(relx = (1 - lrel_lbl_diag)/2, rely = rely_tit_diag)

        x_esq_1, y_esq_1 = 0, alt_bsetas/2
        x_inf_1, y_inf_1 = x_esq_1 + larg_bseta, y_esq_1 - alt_bsetas/2
        x_sup_1, y_sup_1 = x_esq_1 + larg_bseta, y_esq_1 + alt_bsetas/2

        x_dir_2, y_dir_2 = larg_canva_bs, alt_bsetas/2
        x_inf_2, y_inf_2 = x_dir_2 - larg_bseta, y_dir_2 - alt_bsetas/2
        x_sup_2, y_sup_2 = x_dir_2 - larg_bseta, y_dir_2 + alt_bsetas/2

        pts_seta_esq = (x_esq_1, y_esq_1, x_inf_1, y_inf_1, x_sup_1, y_sup_1)
        pts_seta_dir = (x_dir_2, y_dir_2, x_inf_2, y_inf_2, x_sup_2, y_sup_2)
        
        seta_esq_graf = canva_setas_grafs.create_polygon(pts_seta_esq, fill=cor_setas, outline='black')
        seta_dir_graf = canva_setas_grafs.create_polygon(pts_seta_dir, fill=cor_setas, outline='black')

        seta_esq_diag = canva_setas_diagr.create_polygon(pts_seta_esq, fill=cor_setas, outline='black')
        seta_dir_diag = canva_setas_diagr.create_polygon(pts_seta_dir, fill=cor_setas, outline='black')

        canva_setas_grafs.tag_bind(seta_esq_graf, '<ButtonPress-1>', self.PressSetaEsqGraf)
        canva_setas_grafs.tag_bind(seta_esq_graf, '<ButtonRelease-1>', self.SoltarSetaEsqGraf)

        canva_setas_grafs.tag_bind(seta_dir_graf, '<ButtonPress-1>', self.PressSetaDirGraf)
        canva_setas_grafs.tag_bind(seta_dir_graf, '<ButtonRelease-1>', self.SoltarSetaDirGraf)

        canva_setas_diagr.tag_bind(seta_esq_diag, '<ButtonPress-1>', self.PressSetaEsqDiag)
        canva_setas_diagr.tag_bind(seta_esq_diag, '<ButtonRelease-1>', self.SoltarSetaEsqDiag)

        canva_setas_diagr.tag_bind(seta_dir_diag, '<ButtonPress-1>', self.PressSetaDirDiag)
        canva_setas_diagr.tag_bind(seta_dir_diag, '<ButtonRelease-1>', self.SoltarSetaDirDiag)

        janela.mainloop() 

    def SelecionarCB(self, evento): #Essa função permite que a seleção do checkbox seja feita com o mouse

            x, y = evento.x, evento.y #capturando as coordenadas do botão esquerdo do mouse ao ser pressionado

            for i, (x0, y0, x1, y1) in enumerate(coords_checkboxes): 

                if x0 <= x <= x1 and y0 <= y <= y1 and self.val_logico_cb[i] == False: #se as coordenadas do botão do mouse estiver sobre o checkbox e se o valor lógico dele for falso

                    self.val_logico_cb[i] = True #ele muda para verdadeiro
                    self.val_logico_cb[i-1] = False #o outro checkbox muda para falso

                    self.MarcarCB() #e a marcação no interior do checkbox aparece

    def MarcarCB(self): #Essa função cria a marcação no interior do checkbox quando ele é selecionado

        canva_checkbox.delete("all") #limpando o canva dos checkboxes

        for i, (valor_logico, (x0, y0, x1, y1)) in enumerate(zip(self.val_logico_cb, coords_checkboxes)):

            canva_checkbox.create_oval(x0, y0, x1, y1, outline="black", width=2, fill="white" if valor_logico else "white") #Criando o círculo dos checkboxes

            if valor_logico: #se o valor lógico de um checkbox for TRUE,

                #as coordenadas do centro do círculo são calculadas

                centro_cb_x = (x0 + x1) / 2 
                centro_cb_y = (y0 + y1) / 2
                espaçamento = 6.4

                canva_checkbox.create_oval(centro_cb_x - espaçamento, centro_cb_y - espaçamento, centro_cb_x + espaçamento, centro_cb_y + espaçamento, outline="black", width=0, fill="black") #e o círculo interno é criado com uma margem especificada

    def PressSetaEsqDiag(self, evento):
        
        canva_setas_diagr.itemconfig(seta_esq_diag, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        canva_setas_diagr.move(seta_esq_diag, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSetaEsqDiag(self, evento):

        canva_setas_diagr.itemconfig(seta_esq_diag, fill='white')  # Restaura a cor original
        canva_setas_diagr.move(seta_esq_diag, 0, -2)  # Move o triângulo de volta para cima

        if plot_inicio==True:

            self.indice_diag = (self.indice_diag - 1)%len(self.lista_str_result)
            str_result = self.lista_str_result[self.indice_diag]
            self.ExibirDiagrama(str_result)

    def PressSetaDirDiag(self, evento):
        
        canva_setas_diagr.itemconfig(seta_dir_diag, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        canva_setas_diagr.move(seta_dir_graf, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSetaDirDiag(self, evento):

        canva_setas_diagr.itemconfig(seta_dir_diag, fill='white')  # Restaura a cor original
        canva_setas_diagr.move(seta_dir_diag, 0, -2)  # Move o triângulo de volta para cima

        if plot_inicio==True:
        
            self.indice_diag = (self.indice_diag + 1)%len(self.lista_str_result)
            str_result = self.lista_str_result[self.indice_diag]
            self.ExibirDiagrama(str_result)

    def PressSetaEsqGraf(self, evento):
        
        canva_setas_grafs.itemconfig(seta_esq_graf, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        canva_setas_grafs.move(seta_esq_graf, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSetaEsqGraf(self, evento):

        canva_setas_grafs.itemconfig(seta_esq_graf, fill='white')  # Restaura a cor original
        canva_setas_grafs.move(seta_esq_graf, 0, -2)  # Move o triângulo de volta para cima
        
        if plot_inicio == True:

            self.indice_graf = (self.indice_graf - 1)%len(self.lista_str_props)
            prop = self.lista_str_props[self.indice_graf]
            self.ExibirGrafico(prop)

    def PressSetaDirGraf(self, evento):
        
        canva_setas_grafs.itemconfig(seta_dir_graf, fill='#bdbdbd')  # Muda a cor do triângulo ao pressionar
        canva_setas_grafs.move(seta_dir_graf, 0, 2)  # Move o triângulo ligeiramente para baixo

    def SoltarSetaDirGraf(self, evento):

        canva_setas_grafs.itemconfig(seta_dir_graf, fill='white')  # Restaura a cor original
        canva_setas_grafs.move(seta_dir_graf, 0, -2)  # Move o triângulo de volta para cima
        
        if plot_inicio == True: 
            
            self.indice_graf = (self.indice_graf + 1)%len(self.lista_str_props)
            prop = self.lista_str_props[self.indice_graf]
            self.ExibirGrafico(prop)

    def ExibirDiagrama(self, info):

        self.info = info
        self.resultado.Diagrama(self.info)
        lbl_tit_diag.config(text = info)
        lrel_lbl_diag = lbl_tit_diag.winfo_reqwidth()/larg_canva_bs
        lbl_tit_diag.place(relx = (1 - lrel_lbl_diag)/2, rely = rely_tit_diag)
        canvas_diag = FigureCanvasTkAgg(fig1, master=self.frame_diagr)
        canvas_diag.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)
        canvas_diag.draw()

    def ExibirGrafico(self, prop):

        self.prop = prop
        self.resultado.Grafico(self.prop)
        lbl_tit_graf.config(text = prop)
        lrel_lbl_graf = lbl_tit_graf.winfo_reqwidth()/larg_canva_bs
        lbl_tit_graf.place(relx = (1 - lrel_lbl_graf)/2, rely = rely_tit_graf)
        canvas_graf = FigureCanvasTkAgg(fig2, master=self.frame_grafs)
        canvas_graf.get_tk_widget().place(relx=0,rely=0, relwidth=1, relheight=1)
        canvas_graf.draw()

    def Input(self):

        #Dados de entrada (input)

        self.indice_graf = 0
        self.indice_diag = 1

        spin1 = Rational(self.entr_spin1.get())
        spin2 = Rational(self.entr_spin2.get())
        int_zmn_abs = Rational(self.entr_int_zmn.get())
        int_dip_abs = Rational(self.entr_int_dip.get())
        sinal_J = int(self.val_logico_cb[0])*'+' + int(self.val_logico_cb[1])*'-'

        self.sistema = Sistema([spin1, spin2], sinal_J, [int_zmn_abs, int_dip_abs])
        self.lista_str_props = self.sistema.lista_propriedades
        self.resultado = Resultados(self.sistema)
        self.lista_str_result = self.resultado.lista_resultados[0]
        self.ExibirGrafico(self.lista_str_props[self.indice_graf])
        self.ExibirDiagrama(self.lista_str_result[self.indice_diag])

interface = Interface('USUARIO').ConfigInterface()