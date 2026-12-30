from sympy import Number, Matrix, Expr, Mul, limit, S, nan
from collections import namedtuple
from itertools import chain
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
from matplotlib import rcParams
from matplotlib.lines import Line2D
from matplotlib.text import Text
from descricao import Descricao
from expressoes import Expressoes
from sistema import Sistema
from decimal import Decimal
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
import math

class Resultados:

    def __init__(self, conj_spins, conj_inters):

        #Conjuntos das interações

        self.conj_inters = {

            conj_inters: (
                           (
                                'H + Z + D', #Título do checkbox e diagrama
                                'Interação Heisenberg + Zeeman + Dipolar', #Tool tip
                           ), 
                           '#fdff8f' #Cor do gráfico e diagrama
                        ),
            (0, conj_inters[1]): (
                                    (
                                        'H + D', #Título do checkbox e diagrama
                                        'Interação Heisenberg + Dipolar', #Tool tip 
                                    ), 
                                    '#9cffa0' #Cor do gráfico e diagrama
                                ),
            (conj_inters[0], 0): (
                                    (
                                        'H + Z', #Título do checkbox e diagrama
                                        'interação Heisenberg + Zeeman', #Tool tip
                                    ), 
                                    '#fc9a9a' #Cor do gráfico e diagrama
                                ),
            (0, 0): (
                        (
                            'H', #Título do checkbox e diagrama
                            'Interação Heisenberg', #Tool tip
                        ), 
                        '#a1efff' #Cor do gráfico e diagrama
                    )
        }

        #Sinais da constante de troca

        self.bools_J = {
            
            True: (
                     (
                        'J > 0', #Título do checkbox
                        'Constante de troca positiva', #Tool tip
                    ), 
                    '#a1efff' #Cor do gráfico
                ),
            False: (
                     (
                         'J < 0', #Título do checkbox
                         'constante de troca negativa', #Tool tip
                    ), 
                    '#fc9a9a' #Cor do gráfico
                )
        }

        #Criando sistemas de spins em todas as situações

        self.sistemas = [
                            [Sistema(conj_spins, bool_J, inters) 
                            for inters in self.conj_inters.keys()] 
                            for bool_J in self.bools_J
                        ]

        self.exprs_salvas = [] #Inicializando lista de funções salvas
        self.pontos_graf = {}
        self.expr = Expressoes() #Criando instância
        self.base_acoplada = Descricao(conj_spins).BaseAcoplada() #Base acoplada

        #PARÂMETROS DE AJUSTE DO DIAGRAMA

        #FIGURA

        self.tam_fig_diag = (8, 2) #Tamanho da figura
        self.dpi_fig_diag = 100 #DPI
        self.cor_fig_diag = '#010a1c' #Cor de fundo
        self.mes_fig_diag = 0.00 #Margem esquerda
        self.mdi_fig_diag = 0.00 #Margem direita
        self.mto_fig_diag = 0.05 #Margem do topo
        self.mba_fig_diag = 0.05 #Margem da base

        #EIXOS

        self.min_x_diag, self.max_x_diag = 0, 10 #Limites de plotagem para o eixo x
        self.dif_x_diag = self.max_x_diag - self.min_x_diag #Diferença entre os limites do eixo 

        #LINHAS DE NÍVEL

        self.lar_colunas = 0.15*self.dif_x_diag #Largura das colunas
        self.esp_colunas = 0.15*self.dif_x_diag #Espaçamento entre as colunas
        self.lar_lin_nvl = 8.0*self.lar_colunas/self.base_acoplada.dim #largura das linhas de energia em pontos
        self.gid_lin_nvl = "linha_de_nivel" #gid das linhas de nível

        #LINHAS TRACEJADAS

        self.lar_trac_diag = 0.5*self.esp_colunas #largura das linhas tracejadas
        self.cor_trac_diag = '#858585' #cor da linha tracejada
        self.tam_trac_diag = 8.0*self.lar_trac_diag #Comprimento dos traços das linhas tracejadas 
        self.mar_trac_diag = 6.0*self.lar_trac_diag #Margem entre os traços das linhas tracejadas
        self.gid_trac_diag = "linha_tracejada" #gid das linhas tracejadas

        #SETAS VERTICAIS

        self.lar_seta_vert = 0.07*self.lar_colunas #largura das linhas verticais
        self.cor_seta = '#858585' #cor das setas verticais
        self.mar_seta = 0.03 #margem relativa da setas verticais sobre a diferença entre os níveis de energia
        self.alt_ponta_seta = 0.04 #Altura da ponta das setas

        #TEXTO
        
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
        self.mar_txt_ket = 0.020 #margem vertical dos kets em relação às linhas de nível
        self.cor_txt_ket = 'white' #cor do texto dos diagramas
        self.tam_fd_txt = 0.5 #tamanho do fundo do texto
        
        self.gid_txt_nvl = 'esquerda' #gid dos textos de níveis de energia
        self.gid_txt_ket = 'topo' #gid dos textos dos kets
        self.gid_txt_col = 'base' #gid dos textos das colunas
        self.gid_txt_dif = 'direita' #gid dos textos das diferenças de energia
                             
        self.tam_leg_col = 15 #Tamanho das legendas das colunas 
        self.cor_leg_col = 'white' #Cor da legenda das colunas 
        self.yrel_leg_cols = 0.05 #Posição relativa y das legendas

        self.cor_fd_txt = '#707070' #cor do fundo do texto
        self.cor_fd_leg_col = 'white' #cor do fundo da legenda das colunas
        self.tra_fd_leg_col = 1.00 #transparência do fundo da legenda das colunas

        #PARÂMETROS DE AJUSTE DAS EXPRESSÕES

        #FIGURA

        self.tam_fig_expr = (6, 6) #Tamanho
        self.dpi_fig_expr = 100 #DPI
        self.cor_fig_expr = '#010a1c' #Cor de fundo
        self.mho_fig_expr = 0.3 #Margem horizontal
        self.mto_fig_expr = 0.2 #Margem do topo
        self.mba_fig_expr = 0.05 #Margem da base

        #TEXTO

        self.tam_txt_mat = 90//self.base_acoplada.dim #Tamanho da fonte da matriz
        self.cor_txt_mat = 'white' #Cor da fonte da matriz

        self.cor_fd_mat = '#010212' #Cor do fundo da matriz
        self.cor_bd_fd_mat = 'none' #Cor da borda de fundo da matriz
        self.tra_fd_mat = 0.7 #Transparência do fundo da matriz
        
        self.tam_txt_eq = 17 #Tamanho do texto das equações
        self.cor_txt_eq = 'white' #Cor do texto das equações
        self.cor_fd_eq = '#010212' #Cor do fundo do texto das equações
        self.cor_bd_fd_eq = 'none' #Cor da borda de fundo das equações
        self.tra_fd_eq = 0.7 #Transparência do fundo das equações

        #PARÂMETROS DE AJUSTE DO GRÁFICO

        #FIGURA

        self.tam_fig_graf = (6, 6) #Tamanho
        self.dpi_fig_graf = 100 #DPI
        self.cor_fig_graf = '#010a1c' #Cor de fundo
        self.mes_fig_graf = 0.32 #Margem esquerda
        self.mdi_fig_graf = 0.30 #Margem direita
        self.mba_fig_graf = 0.15 #Margem da base
        self.mto_fig_graf = 0.10 #Margem do topo
        self.cor_fun_graf = '#010212' #Cor de fundo
        self.tra_fun_graf = 0.70 #Transparência do fundo

        #EIXOS

        self.x_max_curva = 10 #Limite superior da coordenada X do gráfico
        self.x_min_pad = 0 #Limite inferior padrão do eixo x
        self.x_max_pad = 10 #Limite superior padrão do eixo x
        self.x_num_maj_tic_pad = 11 #Número de major ticks no eixo x
        self.x_num_min_tic_pad = 1 #Número de minor ticks entre dois major ticks no eixo x
        self.y_num_maj_tic_pad = 10 #Número de major ticks no eixo y
        self.y_num_min_tic_pad = 1 #Número de minor ticks entre dois major ticks no eixo y
        self.num_pontos = 200 #Número de pontos
        self.cor_marc_eixos = "white" #Cor da marcação dos eixos
        self.lar_marc_eixos = 0.5 #Largura dos traços maiores da marcação dos eixos em pontos tipográficos
        self.tam_marc_eixos = 0.011 #Tamanho dos traços maiores (valor entre 0 e 1)
        self.gid_marc_eixos = "marc" #gid da marcação dos eixos
        self.tam_lbl_eixos = 10 #Tamanho da label dos eixos
        self.mar_lbl_esc_x = 10 #Margem entre a unidade e a escala do eixo x
        self.mar_lbl_esc_y = 10 #Margem entre a unidade e a escala do eixo y
        self.mar_esc_x = -0.03 #Margem entre a escala e o eixo x em unidades de dados
        self.mar_esc_y = -0.03 #Margem entre a escala e o eixo y em unidades de dados
        self.tam_esc_eixos = 10 #Tamanho da escala dos eixos
        self.cor_esc_eixos = "white" #Cor da escala dos eixos
        self.gid_esc_eixos = "esc" #gid da escala dos eixos
        self.mar_max_lim_y = 0.1 #Margem máxima entre os limites do eixos y e os pontos extremos da curva no intervalo presente

        #LINHA

        self.lar_lin_graf = 2 #Espessura da linha
        self.est_lin_graf = [

            '-', #Linha contínua
            '--', #Linha tracejada
            '-.', #Linha alternada
            '..' #Linha pontuada
        ]
        self.tam_pt_graf = 8 #Tamanho do ponto do gráfico
        self.gid_lin_graf = "curva_propriedade" #gid da linha dos gráficos
        self.gid_pt_graf = "ponto_marcador" #gid do ponto marcador no gráfico
        self.gid_tra_graf_x = "linha_tracejada_x" #gid da linha tracejada no eixo x
        self.gid_tra_graf_y = "linha_tracejada_y" #gid da linha tracejada no eixo y

        #LINHAS TRACEJADAS

        self.lar_trac_graf = 0.5 #largura das linhas tracejadas
        self.cor_trac_graf = '#858585' #cor da linha tracejada
        self.tam_trac_graf = 5.0 #Comprimento dos traços das linhas tracejadas 
        self.mar_trac_graf = 15.0 #Margem entre os traços das linhas tracejadas
        self.gid_trac_graf = "linha_tracejada" #gid das linhas tracejadas

        #PARÂMETROS DE AJUSTE DA LEGENDA

        self.dpi_fig_leg = 100 #DPI
        self.cor_fig_leg = '#010a1c' #Cor de fundo
        self.mar_box_fig = 0 #Margem entre box e figura
        self.mar_simb_tit = 0.6 #Margem entre símbolo e titulo
        self.mar_tits = 0.2 #Margem vertical entre os títulos
        self.mar_box_cont = 0.5 #Margem entre a box e o conteúdo
        self.tam_txt_leg = 9 #Tamanho do texto da legenda
        self.cor_txt_leg = 'white' #Cor do texto da legenda

        #PARÂMETROS DE AJUSTE DA TOOL TIP

        self.dpi_tool_tip = 100 #DPI da tool tip
        self.mar_box_tool_tip = 0.04 #Margem da caixa de texto da tool tip
        self.font_tool_tip = 'Verdana' #Fonte do texto da tool tip
        self.tam_tool_tip = 8 #Tamanho do texto da tool tip

        #LATEX

        plt.rcParams['text.usetex'] = True
        plt.rcParams["text.latex.preamble"] = r"\usepackage{mathptmx}"
        plt.rcParams["text.latex.preamble"] = r"\usepackage{bm}"
        plt.rcParams["text.latex.preamble"] = r"\usepackage{amsmath}"

    def NvlEn(self, val_bools): #ESSE MÉTODO RETORNA UMA LISTA CONTENDO OS NÍVEIS DE ENERGIA CORRESPONDENTES AOS CONJUNTOS DE INTERAÇÕES SELECIONADOS

        comb_inters_nvl_key, comb_inters_est_key = {}, {}

        for (sistema, val_bool) in zip(self.sistemas[val_bools[0][0]], val_bools[1][::-1]):
            
            if val_bool:

                comb_inters = sistema.Hamiltoniano().diagonal()
                autval_autest = {}
                
                for ind_en, en in enumerate(comb_inters):

                    if en in autval_autest: autval_autest[en].append(self.base_acoplada.estados[ind_en])
                    else: autval_autest[en] = [self.base_acoplada.estados[ind_en]]

                autest_autval = {self.base_acoplada.estados[i]: comb_inters[i] for i in range(len(self.base_acoplada.estados))}
                key = self.conj_inters[sistema.int_inter_abs]

                comb_inters_nvl_key = {key: dict(sorted(autval_autest.items()))} | comb_inters_nvl_key
                comb_inters_est_key = {key: autest_autval} | comb_inters_est_key

                comb_inters = namedtuple("comb_inters", ["nvlkey", "estkey"])

            else: pass

        return comb_inters(nvlkey = comb_inters_nvl_key, estkey = comb_inters_est_key)

    def LinNvl(self, nvl_inters, eixos_en, ind_col=0): #ESSE MÉTODO GERA AS LINHAS DE NÍVEIS DE ENERGIA

        x_inicial = (self.min_x_diag + self.max_x_diag + (2*ind_col - len(nvl_inters))*(self.lar_colunas + self.esp_colunas) + self.esp_colunas)/2
        x_final = x_inicial + self.lar_colunas
        x_med = (x_inicial + x_final)/2

        (leg_col, cor) = nvl_inters[ind_col][0]
        
        for ind_nvl, nvl in enumerate(nvl_inters[ind_col][1].keys()):

            nivel_coords_x = [x_inicial, x_final]
            nivel_coords_y = 2*[self.expr.FiltrarArgs(nvl, {Number: ()}, Mul).expr]
            str_tex_nvl = self.ExprTex([f"E_{ind_nvl + 1}", sp.latex(nvl).replace(r'\frac', r'\dfrac')])
            str_tex_ket = self.ExprTex(['', '^' + sp.latex(nvl_inters[ind_col][1][nvl]) + '^'])

            lin_nvl, = eixos_en.plot(nivel_coords_x, nivel_coords_y, marker = None, color = cor, linewidth = self.lar_lin_nvl)
            lin_nvl.set_gid((self.gid_lin_nvl, (ind_col, ind_nvl)))

            pos_x, pos_y = x_inicial - self.mar_txt_nvl, self.expr.FiltrarArgs(nvl, {Number: ()}, Mul).expr

            txt_nvl = eixos_en.text(pos_x, 
                                    pos_y, 
                                    str_tex_nvl, 
                                    fontsize=self.tam_txt_nvl, 
                                    fontweight='bold', 
                                    color = cor, 
                                    ha='right', va='center', 
                                    bbox=dict(facecolor=self.cor_fd_nvl, 
                                              edgecolor=self.cor_bd_fd_ket, 
                                              boxstyle=f'round,pad={self.tam_fd_txt}', alpha=self.tra_fd_nvl))
            txt_nvl.set_gid(0 if (ind_col, ind_nvl) == (0, len(nvl_inters[ind_col][1].keys()) - 1) else '')

            pos_x, pos_y = x_med, self.expr.FiltrarArgs(nvl, {Number: ()}, Mul).expr + self.mar_txt_ket*(self.max_energia - self.min_energia)
            
            txt_ket = eixos_en.text(pos_x, 
                                    pos_y, 
                                    str_tex_ket, 
                                    fontsize=self.tam_txt_ket, 
                                    fontweight='bold', 
                                    color = self.cor_txt_ket, 
                                    ha='center', va='bottom', 
                                    bbox=dict(facecolor=self.cor_fd_txt, 
                                              edgecolor=self.cor_bd_fd_ket, 
                                              boxstyle=f'round,pad={self.tam_fd_txt}', 
                                              alpha=self.tra_fd_ket))
            txt_ket.set_gid(3 if (ind_col, ind_nvl) == (0, len(nvl_inters[ind_col][1].keys()) - 1) else '')

        pos_x, pos_y = x_med/self.dif_x_diag, self.yrel_leg_cols

        txt_col = eixos_en.text(pos_x, 
                                pos_y, 
                                leg_col[0], 
                                fontdict = dict(fontsize = self.tam_leg_col, 
                                                fontweight='bold', 
                                                color = self.cor_leg_col, 
                                                family=self.font_txt), 
                                ha='center', va='center', 
                                transform=eixos_en.figure.transFigure)
        txt_col.set_gid(1 if ind_col == 0 else '')
        
        if ind_col<len(nvl_inters)-1: self.LinNvl(nvl_inters, eixos_en, ind_col+1)
        else: return

    def LinTrac(self, cols_inters, eixos_en, ind_col=0): #ESSE MÉTODO GERA AS LINHAS TRACEJADAS ENTRE OS NÍVEIS DE ENERGIA

        for est in ((cols_inters[:-1] and cols_inters[:-1][ind_col]) or {}).keys():

            x_final_lin = (self.min_x_diag + self.max_x_diag + (2*(ind_col + 1) - len(cols_inters))*(self.lar_colunas + self.esp_colunas) - self.esp_colunas)/2 #Coordenada x final das linhas inicializada

            for i in range(3):

                x_inicial_lin, x_final_lin = x_final_lin, x_final_lin + self.esp_colunas/3

                coords_x_linha = [x_inicial_lin, x_final_lin]
                coords_y_linha = [float(self.expr.FiltrarArgs(cols_inters[j][est], {Number: ()}, Mul).expr) for j in (ind_col + int(i>1), ind_col + int(i>0))]
  
                lin_trac, = eixos_en.plot(coords_x_linha, coords_y_linha, 
                                          color = self.cor_trac_diag, 
                                          linestyle='--', 
                                          linewidth = self.lar_trac_diag)
                lin_trac.set_gid(self.gid_trac_diag)
                lin_trac.set_dashes([self.tam_trac_diag, self.mar_trac_diag, 0, 0])

        if ind_col<len(cols_inters)-2: self.LinTrac(cols_inters, eixos_en, ind_col+1)
        else: return
                
    def SetasVert(self, cols_inters, eixos_en, ind_col=0): #ESSE MÉTODO GERA AS SETAS VERTICAIS DE DIFERENÇA DE ENERGIA

        x_lin = (self.min_x_diag + self.max_x_diag + (2*(ind_col + 1) - len(cols_inters))*(self.lar_colunas + self.esp_colunas) - self.esp_colunas)/2
        nvls_col = cols_inters[ind_col].keys()
        
        for ind_nvl in range(len(nvls_col)-1):

            med_niv_energ = self.expr.FiltrarArgs(sum(list(nvls_col)[ind_nvl:ind_nvl+2])/2, {Number: ()}, Mul).expr
            dif_niv_energ = list(nvls_col)[ind_nvl+1] - list(nvls_col)[ind_nvl]

            pos_x, pos_y = x_lin + self.mar_txt_dif, med_niv_energ

            txt_dif = eixos_en.text(pos_x, pos_y, 
                                    self.ExprTex(['', dif_niv_energ]), 
                                    fontdict = dict(fontsize = self.tam_txt_dif, 
                                                    fontweight='bold', 
                                                    color = self.cor_txt_ket, 
                                                    family=self.font_txt), 
                                                    ha='left', va='center', 
                                    bbox=dict(facecolor=self.cor_fd_dif, 
                                                edgecolor=self.cor_bd_fd_ket, 
                                                boxstyle=f'round,pad={self.tam_fd_txt}', 
                                                alpha=self.tra_fd_dif))
            txt_dif.set_gid(2 if (ind_col, ind_nvl) == (len(cols_inters)-1, len(nvls_col)-2) else '')
            
            for i in range(2):

                eixos_en.arrow(x_lin, med_niv_energ, 
                               0, (2*i-1)*float(self.expr.FiltrarArgs((1/2 - self.mar_seta)*dif_niv_energ, {Number: ()}, Mul).expr), 
                               length_includes_head=True, 
                               head_width=(2/(3**1/2))*self.alt_ponta_seta, 
                               head_length=self.alt_ponta_seta, 
                               linewidth=self.lar_seta_vert, 
                               color=self.cor_seta)
                
        if ind_col<len(cols_inters)-1: self.SetasVert(cols_inters, eixos_en, ind_col+1)
        else: return
    
    def Separadores(self, expr_latex): #ESSE MÉTODO GERA OS SINAIS SEPARADORES PARA A EXPRESSÃO LATEX

        seps = [('(', ')'), ('[', ']'), ('{', '}')]
        i, sep = 0, 0
        parenteses = [(ind, car) for ind, car in enumerate(expr_latex) if car=='(' or car==')']

        while parenteses!=[]:

            if parenteses[i][1]=='(' and parenteses[i+1][1]==')' and i<len(parenteses)-1: 
                
                ind_abre = parenteses.pop(i)[0]
                ind_fecha = parenteses.pop(i)[0]
                
                part_str = expr_latex[ind_abre+1:ind_fecha]
                sin = seps[sep] if any(sin in part_str for sin in [seps[0][0], seps[0][1], '+', '-']) or expr_latex[ind_fecha+1]=='^' or expr_latex[ind_fecha+1: ind_fecha+3]=='**' else 2*['@']
                expr_latex = expr_latex[:ind_abre] + sin[0] + part_str + sin[1] + expr_latex[ind_fecha+1:]

                if i>len(parenteses)-1: i=len(parenteses)-1

            else: 
                
                if i<len(parenteses)-2: i+=1
                else:

                    sep = sep + 1 if sep < 2 else 2
                    i = 0

        return expr_latex.replace('@', '')

    def ExprTex(self, expr): #ESSE MÉTODO GERA A EXPRESSÃO LATEX CORRESPONDENTE DO ELEMENTO A SER PLOTADO NA INTERFACE

        str_simb_func, func = expr
        
        if isinstance(func, Matrix):

            expr_latex = sp.latex(func)

            adicoes = {
                
                0: f'${str_simb_func}=', 
                'len': '$'
            }
            substituicoes = {

                'matrix': 'array',
                r'\begin{array}': fr'\begin{{array}}{{{self.base_acoplada.dim*"c"}}}',
                **{simb.name: self.expr.simbols[simb.name][0] for elem in func for simb in elem.free_symbols}
            }

        else:

            expr_latex = func if isinstance(func, str) else str(func)

            adicoes = {
                
                **({0: f"${str_simb_func} = ",
                   'len': "$"} if str_simb_func else {0: '$\\mathbf{', 'len': '}$'} 
                               if isinstance(func, str) else {0: '$', 'len': '$'})
            }
            substituicoes = {

                'log': 'ln',
                ' ': '',
                '+': ' + ',
                '}-': '} - ',
                r'^\left[': '',
                r'\right]^': '',
                r'},\{': ', ',
                r'\left{': r'\left\{',
                r'\right}': r'\right\}',
                r'**2': r'^{2}',
                '*': '',
                **{nome_simb: self.expr.simbols[nome_simb][0] for nome_simb in self.expr.simbols.keys()}
            }

        for ind, string in adicoes.items():

            if type(ind)==int: expr_latex = expr_latex[:ind] + string + expr_latex[ind+1:] if ind else string + expr_latex
            else: expr_latex = expr_latex + string

        expr_latex = self.Separadores(expr_latex)

        for string1, string2 in substituicoes.items(): expr_latex = expr_latex.replace(string1, string2)

        return expr_latex

    def FigDiag(self, val_bools): #ESSE MÉTODO GERA A FIGURA DOS DIAGRAMAS DE ENERGIAS

        fig_diag = Figure(figsize=self.tam_fig_diag, dpi=self.dpi_fig_diag)
        fig_diag.set_facecolor(self.cor_fig_diag)
        fig_diag.subplots_adjust(left=self.mes_fig_diag, 
                                 right=1-self.mdi_fig_diag, 
                                 top=1-self.mto_fig_diag, 
                                 bottom=self.mba_fig_diag)

        eixos_en = fig_diag.add_subplot(111)
        eixos_en.axis('off') #Ocultando eixos

        self.nvls_ests, self.ests_nvls = self.NvlEn(val_bools).nvlkey, self.NvlEn(val_bools).estkey

        list_CombInters = list(chain(*[inters.keys() for inters in list(self.nvls_ests.values())]))

        self.min_energia = float(self.expr.FiltrarArgs(min(list_CombInters), {Number: ()}, Mul).expr) #Mínimo de energia
        self.max_energia = float(self.expr.FiltrarArgs(max(list_CombInters), {Number: ()}, Mul).expr) #Máximo de energia
        
        lar_lin_nvl = float((self.lar_lin_nvl*(self.max_energia - self.min_energia))/(72*eixos_en.get_window_extent().transformed(fig_diag.dpi_scale_trans.inverted()).height)) #Largura das linhas de nível em unidades de energia
        
        eixos_en.set_xlim(self.min_x_diag, self.max_x_diag) #Configurando limites para o eixo x
        eixos_en.set_ylim(self.min_energia - lar_lin_nvl, self.max_energia + lar_lin_nvl) #Configurando limites para o eixo y
        eixos_en.set_position([0, 0, 1, 1])
        
        self.LinNvl(list(self.nvls_ests.items()), eixos_en)
        self.LinTrac(list(self.ests_nvls.values()), eixos_en)
        self.SetasVert(list(self.nvls_ests.values()), eixos_en)
        
        fig_diag.tight_layout()

        self.str_simbs =  [self.expr.simbols[simb.name] for simb in list_CombInters[-1].free_symbols]

        return fig_diag

    def FigsExprs(self, ind): #ESSE MÉTODO GERA A FIGURA DAS EXPRESSÕES LATEX

        figs_exprs = []
        exprs = [prop[0].exprlatex for prop in self.exprs_salvas[1].values() if prop[1]
                ] if ind else [
                self.sistemas[0][0].Hamiltoniano(), 
                self.sistemas[0][0].FuncaoParticao(self.sistemas[0][0].fator_beta).exprlatex
                ]

        for expr in exprs:

            fig_expr = Figure(figsize=self.tam_fig_expr, dpi=self.dpi_fig_expr)
            fig_expr.subplots_adjust(left=self.mho_fig_expr, 
                                     right=1-self.mho_fig_expr, 
                                     top=1-self.mto_fig_expr, 
                                     bottom=self.mba_fig_expr)
            fig_expr.set_facecolor(self.cor_fig_expr)

            eixos_expr = fig_expr.add_subplot(111)
            eixos_expr.axis('off') #Ocultando eixos

            if isinstance(expr, Matrix):
            
                expr_tex_H = self.ExprTex(['H', expr])
                eixos_expr.text(0.5, 0.5, 
                                expr_tex_H, 
                                fontsize=self.tam_txt_mat, 
                                fontweight='bold', 
                                color = self.cor_txt_mat, 
                                ha='center', va='center', 
                                bbox=dict(facecolor=self.cor_fd_mat, 
                                            edgecolor=self.cor_bd_fd_mat, 
                                            boxstyle='round,pad=0.5', 
                                            alpha=self.tra_fd_mat), 
                                transform=fig_expr.transFigure)
                
                self.str_simbs =  [self.expr.simbols[simb.name] for simb in expr.free_symbols]

            else:

                simb, expr_latex = expr
                expr_tex = self.ExprTex((sp.latex(simb), expr_latex))
                eixos_expr.text(0.5, 0.5, 
                                expr_tex, 
                                fontsize=self.tam_txt_eq, 
                                fontweight='bold', 
                                color = self.cor_txt_eq, 
                                ha='center', va='center', 
                                bbox=dict(facecolor=self.cor_fd_eq, 
                edgecolor=self.cor_bd_fd_eq, boxstyle='round,pad=0.5', alpha=self.tra_fd_eq), transform=fig_expr.transFigure)

                self.str_simbs =  [self.expr.simbols[nome_simb] for nome_simb in self.expr.simbols.keys() if nome_simb in expr_latex]

            figs_exprs.append(fig_expr)

        return figs_exprs
    
    def MarcGraf(self, eixos_graf, args_eixos={}, i=0, j=0, max_lar_esc = 0, max_alt_esc = 0): #ESSE MÉTODO CRIA MARCAÇÕES PERSONALIZADAS NOS EIXOS DO GRÁFICO

        if i+j==0:

            if not args_eixos: args_eixos = self.divs_padrao
            
            for el in eixos_graf.get_children():

                gid = el.get_gid() #gid do elemento

                if gid!=None and gid[0] in [self.gid_marc_eixos, self.gid_esc_eixos]: el.remove() #removendo ticks e escalas antigos

        eixo, args = list(args_eixos.items())[j]
        marg = args[i]/10

        if eixo=="x":

            va_min, va_max = eixos_graf.get_xlim()
            vb_min, vb_max = eixos_graf.get_ylim()
            ax = eixos_graf.xaxis

        else:

            va_min, va_max = eixos_graf.get_ylim()
            vb_min, vb_max = eixos_graf.get_xlim()
            ax = eixos_graf.yaxis
 
        for v in np.arange(va_min, va_max + args[i], args[i]):

            if v <= va_max + marg:

                Ca_coords = 2*[v]
                Va_coords = [self.tam_marc_eixos/1.7**i, -self.tam_marc_eixos/1.7**i]
                Vb_coords = [1, 1 - self.tam_marc_eixos/1.7**i]

                if eixo == "x":

                    x_txt, y_txt = v, self.mar_esc_x
                    Xa, Ya = Ca_coords, Va_coords
                    Xb, Yb = Ca_coords, Vb_coords
                    transform = eixos_graf.get_xaxis_transform() #eixo x em dados e eixo y normalizado
                    ha, va = "center", "top"

                else:

                    x_txt, y_txt = self.mar_esc_y, v
                    Xa, Ya = Va_coords, Ca_coords
                    Xb, Yb = Vb_coords, Ca_coords
                    transform = eixos_graf.get_yaxis_transform() #eixo x normalizado e eixo y em dados
                    ha, va = "right", "center"

                txt_esc = self.expr.String(v, args[i])

                marc, = eixos_graf.plot(Xa, Ya,
                                        transform = transform,
                                        color = self.cor_marc_eixos,
                                        linewidth = self.lar_marc_eixos/1.1**i,
                                        solid_capstyle = "butt",
                                        clip_on = False)
                marc, = eixos_graf.plot(Xb, Yb,
                                        transform = transform,
                                        color = self.cor_marc_eixos,
                                        linewidth = self.lar_marc_eixos/1.1**i,
                                        solid_capstyle = "butt",
                                        clip_on = False)
                marc.set_gid((self.gid_marc_eixos, eixo, i, txt_esc))
                
                if i==0:

                    txt = eixos_graf.text(x_txt, y_txt, txt_esc,
                                            fontsize = self.tam_esc_eixos,
                                            color = self.cor_esc_eixos,
                                            transform = transform, 
                                            ha = ha, 
                                            va = va)
                    txt.set_gid((self.gid_esc_eixos, eixo, v))
                    
                    max_lar_esc = max(max_lar_esc,  len(txt_esc)*self.tam_esc_eixos*0.5)
                    max_alt_esc = max(max_alt_esc,  self.tam_esc_eixos*1.2)

                    ax.labelpad = {'x': max_alt_esc + self.mar_lbl_esc_x, 'y': max_lar_esc + self.mar_lbl_esc_y}[eixo]

                else: max_lar_esc, max_alt_esc = 0, 0

        if i<len(args)-1: self.MarcGraf(eixos_graf, args_eixos, i+1, j, max_lar_esc, max_alt_esc)
        else: 
            
            if j<len(args_eixos)-1: self.MarcGraf(eixos_graf, args_eixos, 0, j+1, max_lar_esc, max_alt_esc)
            else: return

    def FigGraf(self, ind, val_bools, dados_eixos): #ESSE MÉTODO GERA A FIGURA DOS GRÁFICOS

        x_min, x_max  = (self.x_min_pad, self.x_max_pad) if '' in dados_eixos else dados_eixos[:2]

        if self.exprs_salvas and self.exprs_salvas[0] != ind or not self.exprs_salvas: self.exprs_salvas = [ind, {}] #(Re)inicializando variável self.exprs_salvas
        else: 
            
            for prop_salva in self.exprs_salvas[1].values(): prop_salva[1] = []

        eq, var, expo = self.sistemas[0][0].Propriedades(ind).func
        self.expo_tex, self.fator_simb_tex = self.ExprTex(['', expo]), self.ExprTex(['', eq.lhs])

        self.legendas = []

        fig_graf = Figure(figsize=self.tam_fig_graf, dpi=self.dpi_fig_graf)
        fig_graf.subplots_adjust(left=self.mes_fig_graf, 
                                 right=1-self.mdi_fig_graf, 
                                 top=1-self.mto_fig_graf, 
                                 bottom=self.mba_fig_graf)
        fig_graf.set_facecolor(self.cor_fig_graf)

        eixos_graf = fig_graf.add_subplot(111)
        eixos_graf.spines['bottom'].set_color('white')
        eixos_graf.spines['top'].set_color('white') 
        eixos_graf.spines['right'].set_color('white')
        eixos_graf.spines['left'].set_color('white')
        eixos_graf.set_facecolor(self.cor_fun_graf)
        eixos_graf.patch.set_alpha(self.tra_fun_graf)
        eixos_graf.set_xlim(x_min, x_max)
        eixos_graf.set_xticks([])
        eixos_graf.set_yticks([])  # tira ticks do eixo Y
        eixos_graf.set_xlabel(self.expo_tex, 
                              color = 'white', 
                              fontsize = self.tam_lbl_eixos, 
                              labelpad = self.mar_lbl_esc_x).set_gid(1)
        eixos_graf.set_ylabel(self.fator_simb_tex, 
                              color = 'white', 
                              fontsize = self.tam_lbl_eixos, 
                              labelpad = self.mar_lbl_esc_y).set_gid(0) 

        pontos_graf = {}

        for bool_J in set([val_bools[0][0], not val_bools[0][1]]):

            for (sistema, bool_inter) in zip(self.sistemas[bool_J], val_bools[1][::-1]):

                if bool_inter:

                    chave = (self.bools_J[sistema.bool_sinal_J], self.conj_inters[sistema.int_inter_abs])
                    ind_tag = 1 if True in val_bools[1][:-1] else 0
                    conj_prop, ind_prop, count = 0, 0, 0

                    if chave in self.exprs_salvas[1]: prop = self.exprs_salvas[1][chave]
                    else: 

                        prop = [sistema.Propriedades(ind), []]
                        self.exprs_salvas[1] = dict(sorted((self.exprs_salvas[1] | {chave: prop}).items(), 
                                                           key = lambda arg: list((self.conj_inters | self.bools_J).values())[::-1].index(arg[0][ind_tag])))
   
                    for (chave_salva, prop_salva) in self.exprs_salvas[1].items():

                        if prop_salva[1]:

                            if chave_salva==chave: pass
                            else:
 
                                if prop_salva[0].func[0].rhs.equals(prop[0].func[0].rhs): 
                                    
                                    conj_prop, ind_prop = prop_salva[1][0], max(ind_prop, prop_salva[1][1]) + 1

                                else: count+=1
                        
                        else: pass

                    prop[1] = [conj_prop, ind_prop] if conj_prop or ind_prop else [count, 0]
                    func, var = prop[0].func[0:2]

                    for val_x in np.arange(x_min, x_max, (x_max - x_min + 1)/self.num_pontos):

                        res = func.rhs.subs(var, val_x)
                        val_y = float(limit(func.rhs, var, val_x)) if res == S.NaN else float(res)

                        if val_x in pontos_graf: pontos_graf[val_x].append(val_y)
                        else: pontos_graf[val_x] = [val_y]

                    conjs_vals_y = list(pontos_graf.values())
                    ind_graf = len(conjs_vals_y[0])-1

                    curva, = eixos_graf.plot(pontos_graf.keys(), #Abscissas
                                             [conj[-1] for conj in conjs_vals_y], #Ordenadas
                                             color = chave[ind_tag][1], #Cor da linha
                                             linestyle = self.est_lin_graf[ind_prop], #Tipo de linha
                                             linewidth = self.lar_lin_graf) #Largura da linha
                    curva.set_gid((self.gid_lin_graf, (-1-ind_graf)))

                    ponto, = eixos_graf.plot(0, 0, 'o', color = chave[ind_tag][1], markersize = self.tam_pt_graf)
                    ponto.set_gid((self.gid_pt_graf, (-1-ind_graf)))
                    ponto.set_visible(False)

                    lin_trac_x, = eixos_graf.plot(0, 0, 
                                                  color = self.cor_trac_graf, 
                                                  linestyle='--', 
                                                  linewidth = self.lar_trac_graf)
                    lin_trac_x.set_gid((self.gid_tra_graf_x, (-1-ind_graf)))
                    lin_trac_x.set_dashes([self.tam_trac_graf, self.mar_trac_graf, 0, 0])
                    lin_trac_y, = eixos_graf.plot(0, 0, 
                                                  color = self.cor_trac_graf, 
                                                  linestyle='--', 
                                                  linewidth = self.lar_trac_graf)
                    lin_trac_y.set_gid((self.gid_tra_graf_y, (-1-ind_graf)))
                    lin_trac_y.set_dashes([self.tam_trac_graf, self.mar_trac_graf, 0, 0])

                    self.legendas.insert(0, [Line2D([0], [0], 
                                                    color=chave[ind_tag][1], 
                                                    linestyle=self.est_lin_graf[ind_prop], 
                                                    lw=self.lar_lin_graf, 
                                                    label=self.ExprTex(['', chave[ind_tag][0][0]]))]
                                        )

                else: pass

        if '' in dados_eixos:

            total_vals_y = sum([pontos_graf[val_x] for val_x in pontos_graf.keys() if x_min <= val_x <= x_max], [])
            min_val_y, max_val_y = min(total_vals_y), max(total_vals_y)
            dif_y = max_val_y - min_val_y
            num_inter_x = (self.x_num_min_tic_pad + 1)*(self.x_num_maj_tic_pad - 1)

            if dif_y == 0:

                num_inter_y = (self.y_num_min_tic_pad + 1)*self.y_num_maj_tic_pad

                y_minti_pad = 10/num_inter_y
                y_majti_pad = 10/self.y_num_maj_tic_pad
                y_min = min_val_y - 5
                y_max = min_val_y + 5

            else:

                num_inter_y = (self.y_num_min_tic_pad + 1)*(self.y_num_maj_tic_pad - 1)

                for i, car in enumerate(str(dif_y)):

                    if not (car == '0' or car == '.'): 
                        
                        zeros = i if i == 0 else i - 1
                        break

                while dif_y*10**zeros < num_inter_y: zeros+=1

                for i in range(int(dif_y*10**(zeros - 1)), int(dif_y*10**zeros) + 1):

                    div = i/num_inter_y

                    if div == int(div): dif_lim_y = i/10**zeros
                    elif div != int(div) and div > 1: dif_lim_y = math.ceil(div)*num_inter_y/10**zeros

                num_dec = len(str(dif_lim_y).split('.')[1].rstrip('0')) if '.' in str(dif_lim_y) else 0
                
                y_minti_pad = math.trunc((dif_lim_y/num_inter_y)*10**(num_dec + 1))/10**(num_dec + 1)
                y_majti_pad = y_minti_pad*(self.y_num_min_tic_pad + 1)
                y_min = 0.5*(min_val_y + max_val_y - dif_lim_y)
                y_max = y_min + dif_lim_y

            x_minti_pad = (x_max - x_min)/num_inter_x
            x_majti_pad = x_minti_pad*(self.x_num_min_tic_pad + 1)

        else: x_majti_pad, x_minti_pad, y_min, y_max, y_majti_pad, y_minti_pad = dados_eixos[2:]

        self.divs_padrao = {'x': [abs(x_majti_pad), abs(x_minti_pad)], 
                            'y': [abs(y_majti_pad), abs(y_minti_pad)]} #Divisões-padrão dos eixos
        
        eixos_graf.set_ylim(y_min, y_max) #Configurando limites para o eixo y
        self.MarcGraf(eixos_graf) #Gerando marcadores nos eixos

        return fig_graf
    
    def FigsLeg(self):

        figs_leg = []
        lar_fig_max, alt_fig_max = 0, 0

        for legenda in self.legendas:

            fig_leg = Figure(figsize=(1, 1), dpi=self.dpi_fig_leg)
            fig_leg.set_facecolor(self.cor_fig_leg)
            figs_leg.append(fig_leg)

            canvas = FigureCanvas(fig_leg)  # Necessário para calcular bbox

            eixos_leg = fig_leg.add_subplot(111)
            eixos_leg.axis('off')

            leg = eixos_leg.legend(

                handles=legenda, #Lista de objetos Line2D
                fontsize = self.tam_txt_leg, #Tamanho da fonte
                labelcolor = self.cor_txt_leg, #Cor da fonte
                loc='upper left', #Âncora da legenda
                bbox_to_anchor=(0, 1), #Posição da âncora
                bbox_transform=fig_leg.transFigure, #Sistema métrico
                frameon=False, #Ocultando caixa
                borderaxespad=self.mar_box_fig, #Margem entre box e figura
                handletextpad=self.mar_simb_tit, #Margem entre símbolo e texto
                labelspacing=self.mar_tits, #Margem vertical entre labels
                borderpad=self.mar_box_cont #Margem entre box e o conteúdo
            )

            bbox = leg.get_window_extent(renderer=canvas.get_renderer())
            lar_fig_max, alt_fig_max = max(lar_fig_max, bbox.width/fig_leg.dpi), max(alt_fig_max, bbox.height/fig_leg.dpi) 

        for fig in figs_leg: fig.set_size_inches(lar_fig_max, alt_fig_max)

        return figs_leg

    def FigToolTip(self, inds): #ESSE MÉTODO GERA A FIGURA DAS TOOL TIPS

        if inds[0]: 
            
            if inds[1]:

                leg = self.legendas[inds[3]][0].get_label()

                if inds[2]: tool_tip = fr"{leg}"
                else: tool_tip = fr"Plotar expressão para {leg}"               

            else: tool_tip = '\n'.join([fr"{self.ExprTex(['', simb])}: \text{{{desc}}}" for simb, desc in self.str_simbs])

        else: 
            
            if inds[1]:

                if inds[2]:

                    nvls_ests = list(list(self.nvls_ests.values())[inds[3]].items())[inds[4]]
                    tool_tip = f"Nível de energia {self.ExprTex(['', nvls_ests[0]])} ocupado pelo {["singleto", "dupleto", "tripleto"][len(nvls_ests[1])-1]} {self.ExprTex(['', nvls_ests[1]])}"

                else: tool_tip = "Representação do hamiltoniano do sistema na base acoplada"

            else: tool_tip = "Função de partição canônica"

        fig_tool_tip = Figure() # Cria uma figura temporária para medir o tamanho do texto
        canvas = FigureCanvas(fig_tool_tip) # Cria um canvas para renderizar a figura
        ax_tool_tip = fig_tool_tip.add_subplot(111) # Adiciona um eixo à figura
        ax_tool_tip.axis('off') # Desativa os eixos para não exibir nada
        text_tool_tip = ax_tool_tip.text(0, 0, tool_tip, fontsize=self.tam_tool_tip) # Adiciona o texto à figura
        canvas.draw() # Renderiza a figura para calcular o tamanho do texto
        bbox = text_tool_tip.get_window_extent(renderer=canvas.get_renderer()) #Criando caixa delimitadora do texto
        lar_pixels, alt_pixels = bbox.width, bbox.height #Largura e altura do texto em pixels
        plt.close(fig_tool_tip) #Fecha a figura temporária
        lar_fig, alt_fig = lar_pixels/self.dpi_tool_tip + 2*self.mar_box_tool_tip, alt_pixels/self.dpi_tool_tip + 2*self.mar_box_tool_tip 
        fig_size = (lar_fig, alt_fig) if tool_tip else (0, 0)
        fig_tool_tip = Figure(figsize=fig_size, dpi=self.dpi_tool_tip) #Cria uma nova figura com o tamanho do texto
        ax_tool_tip = fig_tool_tip.add_subplot(111) #Adiciona um eixo à nova figura
        ax_tool_tip.axis('off') #Desativa os eixos para não exibi-los
        ax_tool_tip.text(self.mar_box_tool_tip/lar_fig, 
                         1 - self.mar_box_tool_tip/alt_fig, 
                         tool_tip, 
                         fontsize=self.tam_tool_tip, 
                         va='top', 
                         ha='left', 
                         transform=fig_tool_tip.transFigure) #Adiciona o texto à nova figura
            
        return fig_tool_tip
