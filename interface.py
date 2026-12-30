#IMPORTANDO MÓDULOS E BIBLIOTECAS

from sympy.core.numbers import Rational
from tkinter import Tk, messagebox, Frame, Canvas, Button, Label, Entry, Widget, filedialog
from tkinter.ttk import Combobox
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.colors import to_hex
from matplotlib.text import Text
from functools import partial
from expressoes import Expressoes
from resultados import Resultados
from collections import namedtuple
from PIL import ImageGrab
from itertools import product, chain
from decimal import Decimal
import tkinter as tk
import tkinter.font as tkFont
import numpy as np
import tkinter
import math
import threading
import copy
import inspect

janela = Tk()

fator_tela = 0.898 #Porcentagem visível da altura da tela (sem a barra de tarefas do Windows)

lar_tela_pxls = janela.winfo_screenwidth() #Largura da tela em pixels
alt_tela_pxls = janela.winfo_screenheight() #Altura da tela em pixels

lar_jan_pxls = int(lar_tela_pxls) #Largura da janela em pixels
alt_jan_pxls = int(fator_tela*alt_tela_pxls) #Altura da janela em pixels

class Interface:

    #AQUI TEMOS ALGUNS ATRIBUTOS PARA CONFIGURAÇÃO E AJUSTE DA INTERFACE GRÁFICA

    def __init__(self, interface, inds_dados_entr={0: [(0, 1)], 1: [(0, 5)]}):
        
        if type(inds_dados_entr)==list: self.inds_dados_entr = {inds_dados_entr[0]: [2*(inds_dados_entr[1],)]}  
        else:
            
            i_in, inter_j = list(inds_dados_entr.items())[0]
            self.inds_dados_entr = {i_in: [inter_j]} if len(inds_dados_entr)==1 and type(inter_j)==tuple else inds_dados_entr #Índices dos dados a serem exibidos na interface

        self.interface = interface
        self.expr = Expressoes()

        tit_jan = "Cálculo das propriedades de um sistema de dímeros de spins" + " (modo DEMO)" if interface=="DEMO" else ""
        
        janela.title(tit_jan)
        janela.configure(background = '#211954')
        janela.geometry(str(lar_jan_pxls) + "x" + str(alt_jan_pxls))
        janela.resizable(False, False)

        ajust_hor_tela = -int(alt_tela_pxls)//90

        janela.geometry("+{}+{}".format(ajust_hor_tela, 0))

        self.dados_demo = (Rational('1/2'), Rational('1/2'), Rational('0'), Rational('0')) #Dados de entrada para o modo DEMO (s1, s2, a, b)
        self.spin_limit = 2 #Limite para o valor dos spins
        self.inter_limit = 10 #Limite para o valor das interações
        
        #PARÂMETROS DE AJUSTE DOS FRAMES

        self.xrel_frame = 0.01 #Margem dos frames em relação às laterais da janela
        self.yrel_frame = 0.01 #Margem dos frames superior e inferior em relação ao topo e a base da janela
        self.xmrel_frames_dados = 0.002 #Margem horizontal relativa entre os frames de dados
        self.ymrel_frames_dados = 0.005 #Margem vertical relativa entre os frames de dados
        self.mrel_frames_setas = 0.001 #Margem relativa entre os frames das setas
        self.arel_frame_input = 0.060 #Altura relativa do frame do input
        self.arel_frame_setas = 0.040 #Altura relativa do frame das setas
        self.arel_frame_exprs = 0.160 #Altura relativa do frame das expressões
        self.lrel_frame_inpgr = 0.150 #Largura relativa do frame do input gráfico
        self.lrel_bd_int_fram = 0.000 #Largura relativa da borda interna do frame
        self.lrel_bd_ext_fram = 0.0014 #Largura relativa da borda externa do frame
        self.cor_bd_ext_fram = '#2d2275' #Cor da borda externa dos frames
        self.cor_foc_be_fram = '#2d2275' #Cor da borda externa dos frames quando em foco
        self.cor_frame = 'black' #Cor dos frames

        #PARÂMETROS DE AJUSTE DOS TEXTOS

        self.font_txt_tits = 'verdana' #Fonte do texto
        self.cor_txt_tits = 'white' #Cor do texto
        self.cor_fd_tits = self.cor_frame #Cor de fundo do texto
        self.tam_txt_tits = 9 #Tamanho do texto
        self.tits_input = ("s1: ", "s2: ", "bz: ", "D: ") #Títulos do input
        self.tits_inpgr = ("x min: ", "x max: ", "maj. tick inter. x: ", "min. tick inter. x: ", 
                           "y min: ", "y max: ", "maj. tick inter. y: ", "min. tick inter. y: ") #Títulos do input do gráfico
        self.tits_setas = [ #Títulos dos frames das setas

            [["Distribuição de energia", "Propriedades termodinâmicas"]], 
            [["Hamiltoniano e Função de Partição", "Diagrama de energias"], [list(self.expr.simbols.values())[i][1] for i in range(6)]] 
        ]

        self.txt_tool_tip = { #Textos tooltip
            
            Label: {
                        1:  
                            [
                                "Spin 1",
                                "Spin 2",
                                "Intensidade da interação Zeeman como um múltiplo da constante de troca",
                                "Intensidade da interação dipolar como um múltiplo da constante de troca"
                            ],
                        2:  [
                                "Limite inferior do eixo x",
                                "Limite superior do eixo x",
                                "Intervalo entre ticks maiores consecultivos do eixo x",
                                "Intervalo entre ticks menores consecultivos do eixo x",
                                "Limite inferior do eixo y",
                                "Limite superior do eixo y",
                                "Intervalo entre ticks maiores consecultivos do eixo y",
                                "Intervalo entre ticks menores consecultivos do eixo y",
                                "Posição da legenda"
                            ],
                        3:  [
                                "Constante de troca negativa",
                                "Constante de troca positiva",
                                "Heisenberg",
                                "Heisenberg + Zeeman",
                                "Heisenberg + Dipolar",
                                "Heisenberg + Dipolar + Zeeman"
                        ]
                    },

            Entry: {
                        1:
                            [
                                f"Entre com o valor do spin 1 (múltiplo de 1/2 e até {self.spin_limit})",
                                f"Entre com o valor do spin 2 (múltiplo de 1/2 até {self.spin_limit})",
                                f"Entre com um valor para a interação Zeeman (de 0 a {self.inter_limit})",
                                f"Entre com um valor para a interação dipolar (de 0 a {self.inter_limit})"
                            ],
                        2:  [   
                                "Digite um valor para redefinir o limite mínimo de x",
                                "Digite um valor para redefinir o limite superior de x",
                                "Digite um valor para redefinir o intervalo entre os ticks maiores do eixo x",
                                "Digite um valor para redefinir o intervalo entre os ticks menores do eixo x",
                                "Digite um valor para redefinir o limite mínimo de y",
                                "Digite um valor para redefinir o limite superior de y",
                                "Digite um valor para redefinir o intervalo entre os ticks maiores do eixo y",
                                "Digite um valor para redefinir o intervalo entre os ticks menores do eixo y"
                            ]
                    },

            Combobox: { 1:
                            [   
                                "Selecione a posição da legenda no gráfico"
                            ]
                    },
            Canvas: {
                
                        1:

                            [    
                                "Voltar", 
                                "Avançar"
                            ]

            }
        }
        self.font_tool_tip = 'verdana' #Fonte do texto da tool tip
        self.tam_tool_tip = 8 #Tamanho do texto da tool tip
        self.delay_tool_tip = 600 #Tempo de delay em milissegundos para exibir a tool tip
        self.msg_delay = [ #Mensagem de carregamento dos dados

            [["Gerando expressão", "Gerando expressão"], ["Plotando diagrama"]],
            [["Gerando expressão", "Plotando gráfico"]]
        ]
        self.fd_msg_delay = self.cor_frame #Fundo da mensagem de carregamento
        self.cor_msg_delay = 'white' #Cor da mensagem de carregamento 
        self.font_msg_delay = 'verdana' #Fonte da mensagem de carregamento
        self.tam_msg_delay = 10 #Tamanho do texto de carregamento

        #PARÂMETROS DE AJUSTE DAS ENTRADAS

        self.cor_fd_entr = 'white' #Cor de fundo das entradas
        self.cor_txt_entr = 'black' #Cor do texto das entradas
        self.font_txt_entr = 'verdana' #Fonte do texto das entradas
        self.tam_txt_entr = 10 #Tamanho do texto das entradas
        self.limit_carac = 10 #Limite de caracteres
        self.lrel_entr = 0.030 #Largura relativa das entradas
        self.arel_entr = 0.034 #Altura relativa das entradas
        self.lrel_sel = 0.08 #Largura relativa do seletor
        self.xrel_input = 0.01 #Posição do campo do input
        self.xrel_cboxs_user = 0.38 #Posição do campo dos checkboxes no modo usuário
        self.xrel_cboxs_test = 0.02 #Posição do campo dos checkboxes no modo teste
        self.mrel_lbl_entr_inp = 0.00 #margem relativa das labels em relação à respectiva entrada
        self.mrel_lbl_entr_inpgr = 0.003 #margem relativa das labels em relação à respectiva entrada
        self.mrel_entr_lbl = 0.015 #margem relativa entre a entrada e a label seguinte

        #PARÂMETROS DE AJUSTE DOS BOTÕES

        self.lrel_bot = 0.070 #Largura relativa dos botões do input
        self.arel_bot = 0.035 #Altura relativa dos botões do input
        self.bd_int_bot = 0.0025 #Largura relativa da borda interna dos botões
        self.cor_bot = 'white' #Cor dos botões
        self.txt_bots = ["Calcular", "Plotar", "Salvar figura", "Resetar"] #Texto dos botões
        self.cor_txt_bot = 'black' #Cor do texto dos botões
        self.mrel_el_bot = 0.025 #Margem relativa do botão em relação ao último elemento do campo 

        #PARÂMETROS DE AJUSTE DOS CHECKBOXES

        self.campo_cb = None
        self.frame_leg = None
        self.drel_checkbox = 0.015 #Diâmetro do círculo externo do checkbox
        self.drel_circ_int = 0.0123 #Diâmetro do círculo interno do checkbox
        self.corp_cb_atv = "white" #Cor do preenchimento do checkbox quando ativado
        self.corp_cb_dstv = '#5E5E5E' #Cor do preenchimento do checkbox quando desativado
        self.corp_circ_ext = "white" #Cor do preenchimento do círculo interno do checkbox
        self.corp_circ_int = "black" #Cor do preenchimento do círculo interno do checkbox
        self.mrel_cb_lbl = 0.011 #margem relativa do checkbox em relação à label seguinte
        self.mrel_lbl_cb = 0.0025 #margem relativa das labels em relação aos respectivos checkboxes
        self.mrel_cb_bar = 0.015 #Margem relativa entre o checkbox e a barra vertical
        self.mrel_bar_lbl = 0.015 #Margem relativa entre a barra e a label
        self.lrel_bar = 0.0025 #Largura relativa da barra vertical
        self.arel_bar = 0.035 #Altura relativa da barra vertical

        #PARÂMETROS DE AJUSTE DAS SETAS

        self.trel_seta = 0.012 #Tamanho relativo das setas
        self.mrel_setas = 0.2 #Margem relativa entre as setas
        self.cor_bd_ext_seta = '#6c788c' #Cor da borda externa das setas
        self.lrel_bd_ext_seta = 0.001 #Largura relativa da borda externa das setas
        self.cor_setas = 'white' #Cor normal das setas
        self.cor_setas_press = '#bdbdbd' #Cor das setas quando pressionadas
        self.yrel_seta_press = 0.002 #Deslocamento relativo vertical das setas quando pressionadas

        #PARÂMETROS DE AJUSTE DA LEGENDA

        self.mrel_leg_x = 0.976 #Margem relativa da legenda em relação ao eixo x do gráfico
        self.mrel_leg_y = 0.970 #Margem relativa da legenda em relação ao eixo y do gráfico
        self.anc_frame_leg = 'ne' #Âncora do frame da legenda
        self.cor_frame_leg = '#211954' #Cor do frame da legenda
        self.lrel_be_fra_leg = 0.001 #Largura da borda externa do frame da legenda
        self.cor_be_fra_leg = 'white' #Cor da borda externa do frame da legenda
        self.cor_foc_be_leg = 'white' #Cor da borda externa do frame da legenda quando em foco
        self.mrel_boxes_leg = 0.0015 #Margem relativa entre as caixas da legenda
        self.mrel_leg_frame = 0.0020 #Margem relativa entre as caixas da legenda e as bordas do frame
        self.cor_box_press = '#010212' #Cor das caixas da legenda ao serem pressionadas

        #PARÂMETROS DE AJUSTE DOS EVENTOS

        self.fmar_mot_y = 2 #Fator de margem do evento motion na direção y em pixels
        self.esc_graf = 0.05 #Fator de escala do gráfico

        #ÂNCORAS DE POSICIONAMENTO DOS ELEMENTOS
        
        self.ancs = {
            
            'Superior esquerdo': ('nw', (0, 1)), 'Superior': ('n', (0.5, 1)), 'Superior direito': ('ne', (1, 1)),
            'Esquerdo': ('w', (0, 0.5)), 'Centro': ('center', (0.5, 0.5)), 'Direito': ('e', (1, 0.5)),
            'Inferior esquerdo': ('sw', (0, 0)), 'Inferior': ('s', (0.5, 0)), 'Inferior direito': ('se', (1, 0))
        }

        #PARÂMETROS DE AJUSTE DO ARQUIVO

        self.tit_pad_arq = "Salvar figura"
        self.ext_pad_arq = ".jpg"
        self.mar_cap = 20 #Margem da captura em relação à figura
        
        #ARGUMENTOS DOS CONSTRUTORES

        self.frame_args = { #Argumentos do construtor Frame

            'master': janela,
            'bd': self.lrel_bd_int_fram*lar_jan_pxls,
            'bg': self.cor_frame,
            'highlightbackground': self.cor_bd_ext_fram,
            'highlightcolor': self.cor_foc_be_fram,
            'highlightthickness': self.lrel_bd_ext_fram*lar_jan_pxls
        }

        self.canvas_args = { #Argumentos do construtor Canvas

            'bd': 0,
            'highlightthickness': 0
        }

        self.seta_args = { #Argumentos das setas

            'fill': self.cor_setas, 
            'outline': self.cor_bd_ext_seta, 
            'width': self.lrel_bd_ext_seta*lar_jan_pxls, 
            'tags': ('seta',)
        }

        self.txt_input_args = { #Argumentos do texto dos campos

            'fg': self.cor_txt_tits, 
            'font': (self.font_txt_tits, self.tam_txt_tits, 'bold')
        }

        self.txt_delay_args = { #Argumento do texto dos delays

            'bg': self.fd_msg_delay, 
            'fg': self.cor_msg_delay, 
            'font': (self.font_msg_delay, self.tam_msg_delay)
        }

        self.entr_args = { #Argumentos do construtor Entry
            
            'font': (self.font_txt_entr, self.tam_txt_entr),
            'bg': self.cor_fd_entr,
            'fg': self.cor_txt_entr,
        }

        self.botao_args = { #Argumentos do construtor Button

            'bd': self.bd_int_bot*lar_jan_pxls, 
            'bg': self.cor_bot, 
            'fg': self.cor_txt_bot, 
            'font': ('verdana', 8, 'bold')
        }

        self.sel_args = { #Argumentos do construtor Combobox
            
                            'values': tuple(self.ancs.keys()),
                            'state': "readonly"
                        }

        #EVENTOS

        self.eventos_tk = ["<Enter>", "<Leave>", "<ButtonPress-1>", "<ButtonRelease-1>", "<Button-1>"]
        self.eventos_mpl = ["motion_notify_event", "scroll_event", "button_press_event", "button_release_event"]

        erros = []
        condicoes = [

            self.interface in ['USUARIO', 'DEMO'],
            all(i<len(self.tits_setas[0][0]) and inter[0]<=inter[1]<len(self.tits_setas[1][i]) for i in self.inds_dados_entr for inter in self.inds_dados_entr[i])
        ]

        try:

            if all(condicoes): self.ElementosPrincipais()
            else: 
                
                if not condicoes[0]: erros.append("- Modo GUI não encontrado!")
                if not condicoes[1]: erros.append("- Índice(s) não existente(s)!")
                
                raise ValueError('\n\n'.join(erros))
        
        except ValueError as ve: messagebox.showerror("Erros:", f"{ve}")

    def ElementosPrincipais(self): #ESSE MÉTODO CRIA OS ELEMENTOS DA INTERFACE GRÁFICA QUE INDEPENDEM DOS DADOS DO USUÁRIO
        
        #FRAMES

        rely_frame_exprs = self.yrel_frame + self.arel_frame_input + self.ymrel_frames_dados #Posição vertical do frame das expressões

        self.frame_input = Frame(**self.frame_args, 
                                 height = self.arel_frame_input*alt_jan_pxls,
                                 width = (1 - 2*self.xrel_frame)*lar_jan_pxls) #Frame do campo input
        self.frame_input.place(relx = self.xrel_frame, 
                               rely = self.yrel_frame, 
                               anchor = 'nw') #Posicionando frame do input
        self.frames_select = [Frame(**self.frame_args, 
                              height = self.arel_frame_setas*alt_jan_pxls,
                              width = (1 - 2*self.xrel_frame)*lar_jan_pxls) for i in range(2)] #Frame dos campos de setas

        self.frame_exprs = Frame(**self.frame_args, 
                                 height = (1 - rely_frame_exprs - self.yrel_frame)*alt_jan_pxls,
                                 width = (1 - 2*self.xrel_frame)*lar_jan_pxls) #Frame das expressões
        self.frame_exprs.id = ('dados', 0) #id do frame das expressões
        self.frame_exprs.place(relx = self.xrel_frame, 
                               rely = rely_frame_exprs, 
                               anchor = 'nw') #Posicionando frame das expressões
        
        self.frame_plots = Frame(**self.frame_args, 
                                 height = 0,
                                 width = (1 - 2*self.xrel_frame)*lar_jan_pxls) #Frame dos gráficos e diagramas
        self.frame_plots.id = ('dados', 1) #id do frame dos gráficos e diagramas

        self.frame_inpgr = Frame(**self.frame_args, 
                                 height = 0,
                                 width = self.lrel_frame_inpgr*lar_jan_pxls) #Frame do input do gráfico

        #BOTOES

        self.bot_salvar = Button(self.frame_input,
                                 text = self.txt_bots[2],
                                 **self.botao_args, 
                                 width = int(0.12*self.lrel_bot*lar_jan_pxls), 
                                 height = int(0.03*self.arel_bot*alt_jan_pxls))

        #LABELS

        self.label_tool_tip = Label(master = janela, 
                                    text='', 
                                    justify='left', 
                                    font=(self.font_tool_tip, self.tam_tool_tip)) #Label da tooltip
        self.labels_delay = [Label(master = [self.frame_exprs, self.frame_plots][i], 
                                   text= '', 
                                   **self.txt_delay_args) for i in range(2)] #Labels do delay

        #CAMPOS DE CONTROLE

        if self.interface=='USUARIO':

            args_input = { #Dicionário de argumentos para o campo do input
            
                (('parcanvas', tuple(self.canvas_args.items())),
                 ('idcanvas', ('classe', 'indtxt')), 
                 ('parlabel', tuple((self.txt_input_args | {'bg': self.cor_fd_tits}).items()))): {
                    (('classe', Entry), 
                     ('arel', self.arel_entr), 
                     ('lrel', self.lrel_entr), 
                     ('labels', self.tits_input),
                     ('parobj', tuple(self.entr_args.items())),
                     ('mreltxtobj', self.mrel_lbl_entr_inp), 
                     ('mrelobjtxt', self.mrel_entr_lbl)): 
                     {(('indtxt', i),
                       ('eventos', (tuple(
                                            {
                                                '<Enter>': lambda event, 
                                                                  i = i, 
                                                                  args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                        args_ttip, 
                                                                                                                        [1, i]),
                                                '<Leave>': self.ApagarToolTip
                                            }.items()
                                        ), 
                                    tuple(
                                            {
                                                '<Enter>': lambda event, 
                                                                  i = i, 
                                                                  args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                        args_ttip, 
                                                                                                                        [1, i]),
                                                '<Leave>': self.ApagarToolTip
                                            }.items()
                                        )
                                    )
                        )): ('pos', i) for i in range(len(self.tits_input))}, 
                    (('classe', Button), 
                     ('arel', self.arel_bot), 
                     ('lrel', self.lrel_bot), 
                     ('labels', ('',)),
                     ('parobj' , tuple((self.botao_args | {'text': self.txt_bots[0], 'command': self.Calcular}).items())),
                     ('mreltxtobj', self.mrel_el_bot), 
                     ('mrelobjtxt', 0), 
                     ('indtxt', 0)): ('pos', len(self.tits_input))
                }
            }
                
            self.campo_input = Campo(self.frame_input,
                                     ('campo_input', 0), 
                                     'width', 
                                     args_input) #Criando o campo do input
            self.campo_input.posicionar(self.xrel_input, 1/2, 'w') #Posicionando o campo input no respectivo frame
        
        else: self.Calcular()

        for i, frame in enumerate(self.frames_select):
        
            val_bool = len(self.inds_dados_entr)==1 and len(list(self.inds_dados_entr.values())[0])==1 and len(set(list(self.inds_dados_entr.values())[0][0]))==1

            args_setas = {(('parcanvas', tuple(self.canvas_args.items())), #Dicionário de argumentos para o campo das setas
                            ('classe', Canvas),
                            ('tipo', 'polygon'), 
                            ('parobj', tuple((self.seta_args | ({'fill': self.corp_cb_dstv} if val_bool else {})).items())), 
                            ('idcanvas', ('classe', 'tipo', 'indtxt')), 
                            ('caracter', 'regular'), 
                            ('arel', self.trel_seta), 
                            ('labels', ('', ' ')), 
                            ('parlabel', tuple((self.txt_input_args | {'bg': self.cor_fd_tits}).items()))):
                            {(('indtxt', i), 
                              ('ang', 90*(2*i - 1)),
                              ('mreltxtobj', self.mrel_setas*i/2), 
                              ('mrelobjtxt', self.mrel_setas*i/2),
                              ('eventos', ((), ('seta', () if val_bool else tuple({ #Eventos das setas   
                                                                                    '<Enter>': lambda event, 
                                                                                                      i = i, 
                                                                                                      args_ttip = [0, 0.04, 's', 'n']: self.ExibirToolTip((event, Widget), 
                                                                                                                                                          args_ttip, 
                                                                                                                                                          [1, i]),
                                                                                    '<Leave>': self.ApagarToolTip,
                                                                                    '<ButtonPress-1>': lambda event: self.PressObj(event),
                                                                                    '<ButtonRelease-1>': lambda event: self.SoltarObj(event)
                                                                                  }.items()))))): ('pos', i) for i in range(2)}
                        }

            campo_setas = Campo(frame,
                                ('campo_setas', i),
                                'width',
                                args_setas) #Criando o campo das setas
            campo_setas.posicionar(0.5, 0.5, 'center') #Posicionando o campo das setas no respectivo frame

        args_inpgr = { #Dicionário de argumentos para o campo do input gráfico
                                            
                        (('parcanvas', tuple(self.canvas_args.items())),
                         ('idcanvas', ('classe', 'indtxt')), 
                         ('parlabel', tuple((self.txt_input_args | {'bg': self.cor_frame}).items()))): {            
                            (('classe', Entry), 
                             ('arel', self.arel_entr), 
                             ('lrel', self.lrel_entr), 
                             ('labels', self.tits_inpgr),
                             ('parobj', tuple(self.entr_args.items())),
                             ('mreltxtobj', self.mrel_lbl_entr_inpgr), 
                             ('mrelobjtxt', self.mrel_entr_lbl)): 
                                    {(('indtxt', i),
                                      ('eventos', (tuple(
                                                            {
                                                                '<Enter>': lambda event, 
                                                                                  i = i, 
                                                                                  args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                                        args_ttip, 
                                                                                                                                        [2, i]),
                                                                '<Leave>': self.ApagarToolTip
                                                            }.items()
                                                        ),
                                                    tuple(
                                                            {
                                                                '<Enter>': lambda event, 
                                                                                  i = i, 
                                                                                  args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                                        args_ttip, 
                                                                                                                                        [2, i]),
                                                                '<Leave>': self.ApagarToolTip,
                                                                '<Return>': lambda event: self.Plotar(("campo_inpgr", "<Return>"))
                                                                
                                                            }.items()
                                                        ) 
                                                   )
                                      )
                                     ): ('pos', i) for i in range(len(self.tits_inpgr))},
                            (('classe', Button), 
                             ('arel', self.arel_bot), 
                             ('lrel', self.lrel_bot), 
                             ('labels', ('',)),
                             ('parobj' , tuple((self.botao_args | {'text': self.txt_bots[3], 'command': lambda: self.Plotar(('campo_inpgr', 'command'))}).items())),
                             ('mreltxtobj', 0), 
                             ('mrelobjtxt', self.mrel_entr_lbl), 
                             ('indtxt', 0)): ('pos', len(self.tits_inpgr)),
                            (('classe', Combobox),
                             ('arel', self.arel_entr), 
                             ('lrel', self.lrel_sel), 
                             ('labels', ('Leg.: ', )),
                             ('parobj', tuple(self.sel_args.items())),
                             ('mreltxtobj', self.mrel_lbl_entr_inpgr), 
                             ('mrelobjtxt', 0), 
                             ('eventos', (tuple(
                                                    {
                                                        '<Enter>': lambda event, 
                                                                          i = 8, 
                                                                          args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                                args_ttip, 
                                                                                                                                [2, i]),
                                                        '<Leave>': self.ApagarToolTip
                                                    }.items()
                                                ), 
                                          tuple(    {
                                                        '<Enter>': lambda event,
                                                                          i = 0, 
                                                                          args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                                args_ttip, 
                                                                                                                                [1, i]),
                                                        '<Leave>': self.ApagarToolTip,
                                                        '<<ComboboxSelected>>': lambda event: self.AtualizarLeg(event)
                                                    }.items()
                                                )
                                        )
                            )
                           ): {(('indtxt', 0),): ('pos', len(self.tits_inpgr) + 1)}
                        }
                    }

        self.campo_inpgr = Campo(self.frame_inpgr,
                                 'campo_inpgr', 
                                 'height',
                                 args_inpgr) #Criando o campo do input gráfico
        
        janela.mainloop()
    
    def ElementosDados(self): #ESSE MÉTODO CRIA OS ELEMENTOS DA INTERFACE GRÁFICA QUE DEPENDEM DOS DADOS DO USUÁRIO

        #FRAMES

        self.frame_tool_tip = Frame(master=janela, 
                                    bd=0, 
                                    highlightthickness=0, 
                                    width=0, 
                                    height=0)
        self.frame_leg = Frame(master=janela,
                               bg=self.cor_frame_leg,
                               highlightbackground = self.cor_be_fra_leg,
                               highlightcolor=self.cor_foc_be_leg,
                               highlightthickness = self.lrel_be_fra_leg*lar_jan_pxls, 
                               bd=self.mrel_leg_frame*lar_jan_pxls,
                               width=0, 
                               height=0)
        self.frame_leg.id = ('leg', 1) #Atribuindo id ao frame das legendas

        #CAMPOS DE CONTROLE

        args_cbs = { #Construindo dicionário de argumentos para criar o campo dos checkboxes

            (('parcanvas', tuple(self.canvas_args.items())), 
             ('parlabel', tuple((self.txt_input_args | {'bg': self.cor_fd_tits}).items()))): {  
                (('classe', Canvas),): {
                    (('tipo', 'oval'), 
                     ('caracter', 'regular'), 
                     ('parobj', (('fill', 'white'), ('tags', ('oval', 'ext')))),
                     ('idcanvas', ('classe', 'tipo', 'indtxt', False)), 
                     ('labels', self.lbls_cb_abrev), 
                     ('arel', self.drel_checkbox),  
                     ('mreltxtobj', self.mrel_lbl_cb)): {
                         (('mrelobjtxt', self.mrel_cb_lbl),): {
                            (('indtxt', i),       
                             ('eventos', (tuple(
                                                    {
                                                        '<Enter>': lambda event, 
                                                                          i = i, 
                                                                          args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                                args_ttip, 
                                                                                                                                [3, i]),
                                                        '<Leave>': self.ApagarToolTip
                                                    }.items()
                                                ), 
                                                ('oval', tuple(
                                                                    { #Eventos dos checkboxes
                                                                        '<Button-1>': lambda event, 
                                                                                             inds_log: self.SelecionarCB(event, 
                                                                                                                         inds_log)
                                                                    }.items()
                                                                )
                                                )
                                            ))): ('pos', i + 1) for i in range(2)
                            }|({
                            (('indtxt', i),      
                             ('eventos', (tuple(
                                                    {
                                                        '<Enter>': lambda event, 
                                                                          i = i, 
                                                                          args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                                args_ttip, 
                                                                                                                                [3, i]),
                                                        '<Leave>': self.ApagarToolTip
                                                    }.items()
                                                ), 
                                                ('oval', tuple(
                                                                    { #Eventos dos checkboxes
                                                                        '<Button-1>': lambda event, 
                                                                                             inds_log: self.SelecionarCB(event, 
                                                                                                                         inds_log)
                                                                    }.items()
                                                                )
                                                )
                                            ))): ('pos', i + 1) for i in range(3, len(self.lbls_cb_abrev))
                            } if len(self.lbls_cb_abrev)>2 else {})
                    }|({
                         (('mrelobjtxt', self.mrel_bar_lbl), 
                          ('indtxt', 2), 
                          ('eventos', (tuple(
                                                {
                                                    '<Enter>': lambda event, 
                                                                      i = 2, 
                                                                      args_ttip = [0, 0.04, 'sw', 'nw']: self.ExibirToolTip((event, Widget), 
                                                                                                                            args_ttip, 
                                                                                                                            [3, i]),
                                                    '<Leave>': self.ApagarToolTip
                                                }.items()
                                            ), 
                                            ('oval', tuple(
                                                                { #Eventos dos checkboxes
                                                                    '<Button-1>': lambda event, 
                                                                                         inds_log: self.SelecionarCB(event, 
                                                                                                                     inds_log)
                                                                }.items()
                                                            )
                                            )
                                    ))): ('pos', 3)
                        } if len(self.lbls_cb_abrev)>2 else {})}
                |({
                    (('tipo', 'rectangle'), 
                     ('idcanvas', ('classe', 'tipo', 'indtxt')), 
                     ('arel', self.arel_bar), 
                     ('lrel', self.lrel_bar), 
                     ('labels', ('',)),
                     ('parobj', (('fill', 'white'), ('tags', ('bar',)))), 
                     ('mreltxtobj', 0), 
                     ('mrelobjtxt', self.mrel_cb_bar), 
                     ('indtxt', 0)): ('pos', 2)
                    } if len(self.lbls_cb_abrev)>2 else {}),
                (('classe', Button), 
                 ('idcanvas', ('classe', 'indtxt')), 
                 ('arel', self.arel_bot), 
                 ('lrel', self.lrel_bot), 
                 ('labels', ('',))): {(('parobj', tuple((self.botao_args | {'text': self.txt_bots[1], 'command': lambda: self.Plotar(('campo_input', 'command'))}).items())), 
                                       ('mreltxtobj', self.mrel_el_bot), 
                                       ('mrelobjtxt', 0), 
                                       ('indtxt', 0)): ('pos', len(self.lbls_cb_abrev) + 1),
                                      (('parobj', tuple((self.botao_args | {'text': self.txt_bots[2], 'command': self.SalvarFigura}).items())),
                                       ('mreltxtobj', self.mrel_el_bot), 
                                       ('mrelobjtxt', 0), 
                                       ('indtxt', 0)): ('pos', len(self.lbls_cb_abrev) + 2)}
            }
        }

        self.campo_cb = Campo(self.frame_input, #Criando campo dos checkboxes
                              ('campo_input', 1), 
                              'width',  
                              args_cbs)
        self.SelecionarCB('', [1]) #Marcando o segundo checkbox

    def ExibirToolTip(self, 
                      evento, 
                      args_ttip, 
                      id_obj = None, 
                      txt_ttip = None, 
                      fig_ttip = None): #ESSE MÉTODO GERA UMA TOOLTIP QUANDO O CURSOR DO MOUSE PASSA POR CIMA DOS ELEMENTOS
        
        widget = evento[0].widget if type(evento[0])==tkinter.Event else evento[0].canvas.get_tk_widget() #Widget algo
        id_widget = widget.id if type(widget)==Canvas else widget.master.id #id do canvas

        mxrel, myrel, anc_obj, anc_ttip = args_ttip #Argumentos da tool tip
        anc = dict(self.ancs.values())[anc_obj]
        x_widget, y_widget = widget.winfo_rootx(), widget.winfo_rooty() - janela.winfo_rooty() + janela.winfo_y() #Coordenadas do widget em pixels na janela

        if type(widget)==Canvas: #Se o widget alvo for um Canvas

            lar_widget, alt_widget = int(widget.cget('width')), int(widget.cget('height'))

            if id_widget[0][1] in ['oval', 'polygon', 'rectangle']: #Se o widget alvo conter um objeto tipo oval, polígono ou retângulo

                coords = widget.coords(widget.find_closest(evento[0].x, evento[0].y))
                coords_x, coords_y = coords[0::2], coords[1::2] #Extraindo as coordenadas do objeto sob o cursor do mouse em relação ao widget 
                x_min, x_max = min(coords_x), max(coords_x)
                y_min, y_max = min(coords_y), max(coords_y)
                x_widget, y_widget = x_widget + x_min + anc[0]*(x_max - x_min), y_widget + y_min + anc[1]*(y_max - y_min) #As coordenadas do objeto na janela são obtidas adicionando o ponto médio à posição do widget

            else: 
                
                if evento[1]==Widget: x_widget, y_widget = x_widget + anc[0]*lar_widget, y_widget + anc[1]*alt_widget
                else:

                    [x_min, y_min], [x_max, y_max] = evento[1]
                    x_widget, y_widget = x_widget + x_min + anc[0]*(x_max - x_min), y_widget + alt_widget - y_min - anc[0]*(y_max - y_min)

        else: #Caso contrário, se o widget alvo não for um Canvas
            
            args_widget = widget.place_info() #Obtendo argumentos do método place do widget 
            lar, alt = (int(args_widget['width']), int(args_widget['height'])) #Largura e altura do widget
            x_widget, y_widget = x_widget + anc[0]*lar, y_widget + anc[1]*alt #Coordenadas do widget na janela

        if fig_ttip == None: #Se não houver um objeto Figure para a tooltip

            if txt_ttip == None: texto = self.txt_tool_tip[type(widget)][id_obj[0]][id_obj[1]] #Textos da tooltip
            else: texto = txt_ttip

            self.tool_tip = self.label_tool_tip #A variável self.tool_tip guarda o objeto Label da tooltip
            self.tool_tip.config(text = texto) #Atualizando objeto Label

        else:

            for widget in self.frame_tool_tip.winfo_children(): widget.destroy() #Limpando o widget
            self.tool_tip = self.frame_tool_tip #A variável self.tool_tip guarda o objeto Frame da tool tip onde será plotada a figura
            self.tool_tip.lift() #Colocando a tool tip acima de todos os widgets da janela
            lar_fig, alt_fig, res_fig = fig_ttip.get_figwidth(), fig_ttip.get_figheight(), fig_ttip.dpi #Obtendo a largura, altura e resolução da figura
            self.tool_tip.config(width = lar_fig*res_fig, 
                                 height = alt_fig*res_fig) #Tornando as dimensões do frame iguais às da figura
            canvas_tool_tip = FigureCanvasTkAgg(fig_ttip, 
                                                master = self.tool_tip) #Criando instância de FigureCanvasTkAgg para fazer conexão do matplotlib com o tkinter
            canvas_tool_tip.get_tk_widget().place(relx = 0, 
                                                  rely = 0, 
                                                  relwidth = 1, 
                                                  relheight = 1) #Posicionando canvas sobre o frame

        #Se o segundo argumento do id do widget for True, a variável self.id_delay recebe um id ao agendar o evento da tooltip

        if id_widget[1][type(widget)!=Label]: self.id_delay = janela.after(self.delay_tool_tip, lambda: self.tool_tip.place(x = x_widget + mxrel*lar_jan_pxls, 
                                                                                                                            y = y_widget + myrel*alt_jan_pxls, 
                                                                                                                            anchor = anc_ttip))
        else: self.id_delay = None #Caso contrário, se for False a variável self.id_delay recebe o valor None

    def ApagarToolTip(self, evento): #ESSE MÉTODO APAGA A TOOLTIP QUANDO O CURSOR DO MOUSE SAI DOS ELEMENTOS

        if self.id_delay is not None: #Se self.id_delay armazenar um id de evento

            janela.after_cancel(self.id_delay) #O evento é cancelado
            self.id_delay = None #self.id_delay recebe o valor None

        if self.tool_tip!=None: self.tool_tip.place_forget() #removendo a tool_tip

    def EventoMPL(self, evento, fig, args_fig_ttip):

        x_c, y_c = evento.xdata, evento.ydata #Coordenadas gráficas do cursor do mouse
        eixos = fig.get_axes()[0] #Eixos da figura
        objs_mpl = eixos.get_lines() #Linhas dos eixos
        canvas = evento.canvas.get_tk_widget() #Canvas da figura
        canvas.id[1][1] = False #Desativando tool tip no id do canvas

        x_min, x_max = eixos.get_xlim() #Extraindo limites do eixo x
        y_min, y_max = eixos.get_ylim() #Extraindo limites do eixo y

        dados_curvas = {} #(Re)inicializando dicionário contendo as ordenadas (chaves) e os gids (valores) das curvas
        absc, orde = set(), set() #(Re)inicializando conjunto de abscissas e ordenadas das marcações

        nomes_objs_pt = [self.resultado.gid_lin_nvl, #Nomes dos objetos matplotlib
                         self.resultado.gid_lin_graf,
                         self.resultado.gid_pt_graf, 
                         self.resultado.gid_tra_graf_x, 
                         self.resultado.gid_tra_graf_y,
                         self.resultado.gid_marc_eixos]
        
        for obj_mpl in objs_mpl:

            gid = obj_mpl.get_gid() #gid do objeto

            if gid!=None:
            
                if gid[0] in nomes_objs_pt[:2]: #Se o objeto for uma curva ou uma linha de nível

                    x_data = np.array(obj_mpl.get_xdata(), dtype=float) #Valores de x do objeto
                    y_data = np.array(obj_mpl.get_ydata(), dtype=float) #Valores de y do objeto

                    x_min_lin, x_max_lin = np.nanmin(x_data), np.nanmax(x_data) #Limites das coordenadas x do objeto
                    y_min_lin, y_max_lin = np.nanmin(y_data), np.nanmax(y_data) #Limites das coordenadas y do objeto

                    lar_lin = obj_mpl.get_linewidth()*fig.dpi/72.0 #Largura do objeto em pixels
                    y = np.interp(x_c, x_data, y_data) #Coordenada y interpolada do objeto

                    #Transformando coordenadas do cursor do mouse de U.D. para pixels
                    (x_c_px, y_c_px), (x_c_px, y_px) = eixos.transData.transform([(x_c, y_c), (x_c, y)])

                    #Armazenando informações do objeto no dicionário dados_curvas
                    dados_curvas[gid] = [(lar_lin,), ((x_min_lin, x_max_lin), (y_min_lin, y_max_lin)), (y, y_px)]

                if gid[0] in nomes_objs_pt[2:5]: self.ponto_graf[gid] = obj_mpl #Se o objeto for um ponto ou linhas tracejadas
                if gid[0] == nomes_objs_pt[5]: #Se o objeto for um traço da escala

                    if gid[1]=='x': absc = absc | {float(gid[3])} #Conjunto das abscissas
                    else: orde = orde | {float(gid[3])} #Conjunto das ordenadas

        if x_c!=None and y_c!=None and x_min <= x_c <= x_max and y_min <= y_c <= y_max:

            for gid in dados_curvas:

                (lar_lin,), ((x_min_lin, x_max_lin), (y_min_lin, y_max_lin)), (y, y_px) = dados_curvas[gid] #Buscando dados das curvas pelo id

                #Se o cursor do mouse estiver sobre uma curva ou uma linha de nível 

                if x_min_lin <= x_c <= x_max_lin and y_px - self.fmar_mot_y*lar_lin/2 <= y_c_px <= y_px + self.fmar_mot_y*lar_lin/2:

                    canvas.id[1][1] = True #A tool tip no id do canvas é ativada

                    if gid[0]==nomes_objs_pt[1]: #Se o objeto for uma curva

                        absc, orde = sorted(list(absc)), sorted(list(orde)) #Listas de abscissas e ordenadas
                        x_r, y_r = 0, 0 #Inicializando posição do cursor

                        for i in range(len(absc[:-1])): 

                            if absc[i] <= x_c < absc[i+1]: #Se a coordenada x do cursor estiver na lista de abscissas
                                
                                x_r = absc[i] #ela armazena a abscissa correspondente
                                break

                        for i in range(len(orde[:-1])): #Se a coordenada y do cursor estiver na lista de ordenadas

                            if orde[i] <= y_c < orde[i+1]: 
                                
                                y_r = orde[i] #ela armazena a ordenada correspondente
                                break

                        for i, nome in enumerate(nomes_objs_pt[2:5]):
                            
                            #coordenadas do objeto
                            coords = ([x_c], [y]) if i==0 else ([x_c, x_c], [y_min, y]) if i==1 else ([0, x_c], [y, y])
                            self.ponto_graf[(nome, gid[1])].set_data(*coords) #Alterando posição do objeto
                            self.ponto_graf[(nome, gid[1])].set_visible(True) #Tornando o objeto visível

                        evento.canvas.draw_idle() #Atualizando canvas

                        coords_area = 2*[[x_c, y_c]] #Coordenadas da área do cursor do mouse em U.D.
                        txt_ttip = f'({x_r}, {y_r})' #Texto da tool tip
                        fig_ttip = None #Não há objeto Figure para a tool tip

                    else: #Caso contrário, se o objeto for uma linha de nível
                        
                        coords_area = [[x_min_lin, y_min_lin], [x_max_lin, y_max_lin]] #Coordenadas da linha
                        txt_ttip = None #Sem texto para a tool tip
                        fig_ttip = self.resultado.FigToolTip(args_fig_ttip[0] + list(gid[1])) #Objeto Figure para a tool tip

                    #Chamando função para exibir a tool tip
                    self.ExibirToolTip((evento, eixos.transData.transform(coords_area).tolist()), 
                                        args_fig_ttip[1],
                                        None,
                                        txt_ttip,
                                        fig_ttip)
                    
                    break
                        
                else: #Se o cursor do mouse não estiver sobre uma curva ou sobre uma linha de nível

                    #Os pontos, as linhas tracejadas e a tool tip são escondidos 
                    
                    if self.ponto_graf: 
                        
                        for i, nome in enumerate(nomes_objs_pt[2:5]): self.ponto_graf[(nome, gid[1])].set_visible(False)
                        evento.canvas.draw_idle()
                        
                    self.ApagarToolTip('')       

    def SelecionarCB(self, evento, inds_vals): #ESSE MÉTODO REGE A PARTE LÓGICA DOS CHECKBOXES

        for ind_val in inds_vals:

            j=0 if ind_val<2 else 1
            k = ind_val-2*j

            val_log_alvo, coords_cbs = [ind_val], [] #Inicializando listas

            if j: 
                    
                if self.inds_setas[0] and self.est_log_cb[j-1]==[True, True]: pass
                elif not self.inds_setas[0] and len(self.est_log_cb[j])==4 and 1<=k<=2 and self.est_log_cb[j][2-k+1]:

                    if self.est_log_cb[j][k]: self.est_log_cb[j][k] = False
                    else:

                        self.est_log_cb[j][k] = True
                        self.est_log_cb[j][2-k+1] = False

                        val_log_alvo.append(4-k+1)

                else: self.est_log_cb[j][k] = not self.est_log_cb[j][k]

            else:

                if self.inds_setas[0] and True not in self.est_log_cb[j+1][:-1]:

                    if self.est_log_cb[j][k] and not self.est_log_cb[j][k-1]: pass
                    else: self.est_log_cb[j][k] = not self.est_log_cb[j][k]

                else:

                    if self.est_log_cb[j][k-1]:

                        if self.est_log_cb[j][k]: self.est_log_cb[j][k] = False
                        else:

                            self.est_log_cb[j][k] = True
                            self.est_log_cb[j][k-1] = False
                            
                            val_log_alvo.append(abs(k-1))

                    else: pass
            
            for val in val_log_alvo:

                for canvas_cb in self.campo_cb.widgets(Canvas):

                    id_cb = canvas_cb.find_withtag(f'ext{val}')

                    if id_cb and canvas_cb.id[0][2]==val: coords_cbs.append(canvas_cb.coords(id_cb[0]))
                    else: pass

            self.MarcarCB(sorted(val_log_alvo), sorted(coords_cbs))

    def MarcarCB(self, inds_vals, coords_cbs): #ESSE MÉTODO CRIA UMA MARCAÇÃO NOS CHECKBOXES QUANDO SELECIONADOS

        for canvas_obj in self.campo_cb.widgets(Canvas):

            if canvas_obj.id[0][0]==Canvas:

                val_bool = self.est_log_cb[0]==[True, True] #variável val_bool

                if canvas_obj.id[0][1]=='oval':

                    canvas_obj.id[0][3] = sum(self.est_log_cb, [])[canvas_obj.id[0][2]] #Atribuindo estado lógico do checkbox ao id do canvas
                    preench, canvas_obj.id[1][1] = (self.corp_cb_dstv, False) if val_bool and canvas_obj.id[0][2]>1 else ( #Definindo preenchimento e atribuindo tooltip ao id do canvas do objeto
                                                   ('white', False) if not val_bool and canvas_obj.id[0][2]<=1 and canvas_obj.id[0][3] else 
                                                   ('white', True))
                    self.ApagarToolTip('')
                
                    if canvas_obj.id[0][2] in inds_vals:

                        x0, y0, x1, y1 = coords_cbs[inds_vals.index(canvas_obj.id[0][2])]

                        if canvas_obj.id[0][3]: #se o valor lógico de um checkbox for TRUE,

                            #as coordenadas do centro do círculo são calculadas

                            centro_cb_x = (x0 + x1)/2 #coordenada x do centro do círculo
                            centro_cb_y = (y0 + y1)/2 #coordenada y do centro do círculo
                            raio_circ_int = round(self.drel_circ_int*lar_jan_pxls/2) #raio do círculo interno

                            canvas_obj.create_oval(centro_cb_x - raio_circ_int, 
                                                   centro_cb_y - raio_circ_int, 
                                                   centro_cb_x + raio_circ_int, 
                                                   centro_cb_y + raio_circ_int, 
                                                   fill = self.corp_circ_int, 
                                                   tags = (f'oval{canvas_obj.id[0][2]}', f'int{canvas_obj.id[0][2]}')) #Criando círculo interno do checkbox

                        else: canvas_obj.delete(f'int{canvas_obj.id[0][2]}') #se o valor lógico for FALSE, o círculo interno é apagado

                    else:

                        canvas_obj.itemconfig(f'ext{canvas_obj.id[0][2]}', fill=preench)

                        for widget in canvas_obj.winfo_children():

                            if type(widget)==Label: widget.config(fg=preench)
                            else: pass

                else:

                    preench = self.corp_cb_dstv if val_bool else 'white'
                    canvas_obj.itemconfig(canvas_obj.gettags(canvas_obj.find_all()[0]), fill=preench)

            else: pass
                    
    def PressObj(self, evento, fig = None): #ESSE MÉTODO ALTERA UM OBJETO CANVAS QUANDO PRESSIONADO
        
        canvas_alvo = evento.widget #canvas que contém a seta pressionada
        id_canvas = canvas_alvo.id #id do canvas

        if self.id_delay is not None:

            janela.after_cancel(self.id_delay)
            self.id_delay = None

        if self.id_animac: janela.after_cancel(self.id_animac)

        if canvas_alvo.id[0][1]=='polygon':

            canvas_alvo.itemconfig(id_canvas[0][2], fill=self.cor_setas_press)  # Muda a cor do triângulo ao pressionar
            canvas_alvo.move(id_canvas[0][2], 0, self.yrel_seta_press*alt_jan_pxls)  # Move o triângulo ligeiramente para baixo

        else: 
            
            self.cor_fig_leg = to_hex(fig.get_facecolor()) #Guardando a cor padrão da figura
            fig.set_facecolor(self.cor_box_press) #Alterando cor da figura
            fig.canvas.draw() #Atualizando figura

    def SoltarObj(self, evento, fig = None): #ESSE MÉTODO ATUALIZA A INTERFACE QUANDO O ELEMENTO É SOLTO
            
        canvas_alvo = evento.widget #canvas que contém a seta pressionada
        id_canvas = canvas_alvo.id #id do canvas

        if canvas_alvo.id[0][1]=='polygon':

            id_canvas_setas = canvas_alvo.master.id[1] #capturando o id do canvas que contém a seta pressionada

            prox_ind = (self.inds_setas[id_canvas_setas] + 2*id_canvas[0][2] - 1)%len(self.tits_setas[id_canvas_setas][self.inds_setas[0] if id_canvas_setas==1 else 0])
            ind_dados_entr = sum([list(range(inters[0], inters[1]+1)) 
                                for inters in self.inds_dados_entr[self.inds_setas[id_canvas_setas-1]]], []) if id_canvas_setas else list(self.inds_dados_entr.keys())

            if prox_ind in ind_dados_entr: self.inds_setas[id_canvas_setas] = prox_ind
            else: 
                
                ind_atual = ind_dados_entr.index(self.inds_setas[id_canvas_setas])
                prox_ind = (ind_atual + 1)%len(ind_dados_entr)
                self.inds_setas[id_canvas_setas] = ind_dados_entr[prox_ind]

            self.inds_setas = [self.inds_setas[i] if i<=id_canvas_setas else 0 for i in range(2)]

            canvas_alvo.itemconfig(id_canvas[0][2], fill=self.cor_setas)  #Restaura a cor original
            canvas_alvo.move(id_canvas[0][2], 0, -self.yrel_seta_press*alt_jan_pxls)  #Move o triângulo de volta para cima
        
            self.atualizar = True #Exibe a legenda

        else: 
            
            fig.set_facecolor(self.cor_fig_leg) #Alterando a cor da figura para padrão
            fig.canvas.draw() #Atualizando figura
            self.ind_leg = id_canvas[0][2] #índice da legenda
            self.atualizar = False #Não gera a legenda uma vez que ela já está gerada
        
        self.AtualizarWidgets()

    def AtualizarWidgets(self): #ESSE MÉTODO POSICIONA E MODIFICA AS ÁREAS DE EXIBIÇÃO À MEDIDA QUE O USUÁRIO NAVEGA NA INTERFACE 
        
        for i, frame in enumerate(self.frames_select):

            rely_frame = self.arel_frame_input + self.yrel_frame + self.mrel_frames_setas + i*(self.arel_frame_setas + self.mrel_frames_setas)
            
            frame.place(relx = self.xrel_frame, 
                        rely = rely_frame)
            label = frame.winfo_children()[0].winfo_children()[1].winfo_children()[0]
            label.config(text = self.tits_setas[i][i*self.inds_setas[0]][self.inds_setas[i]])
            label.place_configure(width=label.winfo_reqwidth(), 
                                  height=label.winfo_reqheight(),
                                  anchor = 'center')

        rely_frame_dado = rely_frame + self.arel_frame_setas + self.ymrel_frames_dados
        lar_frame_graf = (1 - 2*self.xrel_frame)*lar_jan_pxls
        relx_frame_plots = self.xrel_frame
        rely_frame_plots = rely_frame_dado

        if self.inds_setas[0] or self.inds_setas[1]: #Se self.inds_setas = [1, >0] ou [0, 1]

            frame_masters = [self.frame_plots]
            
            if self.inds_setas[1] and not self.inds_setas[0]: #Se self.inds_setas = [0, 1]
                
                if self.est_log_cb[0]==[True, True]: self.SelecionarCB('', [0])
                else:

                    if len(self.est_log_cb[1])==4 and self.est_log_cb[1][1:3]==[True, True]: self.SelecionarCB('', [4])

                self.est_log_cb_salvos = copy.deepcopy(self.est_log_cb)            
                self.frame_exprs.place_forget()
                alt_frame_plots = (1 - rely_frame_dado - self.yrel_frame)*alt_jan_pxls

            else: #Se self.inds_setas = [1, >=0]

                frame_masters.insert(0, self.frame_exprs)
                rely_frame_plots = rely_frame_dado + self.arel_frame_exprs + self.ymrel_frames_dados
                alt_frame_plots = (1 - rely_frame_plots - self.yrel_frame)*alt_jan_pxls

                self.frame_exprs.config(height = self.arel_frame_exprs*alt_jan_pxls)
                self.frame_exprs.place(relx = self.xrel_frame, 
                                       rely = rely_frame_dado)

                self.frame_inpgr.config(height = alt_frame_plots,
                                        width = self.lrel_frame_inpgr*lar_jan_pxls)
                self.frame_inpgr.place(relx = self.xrel_frame,
                                        rely = rely_frame_plots,
                                        anchor = 'nw')

                lar_frame_graf = (1 - self.lrel_frame_inpgr - self.xmrel_frames_dados - 2*self.xrel_frame)*lar_jan_pxls
                relx_frame_plots = self.xrel_frame + self.lrel_frame_inpgr + self.xmrel_frames_dados

            self.frame_plots.config(height = alt_frame_plots, 
                                    width = lar_frame_graf)

            self.campo_cb.recuperar()
            self.campo_cb.posicionar(self.xrel_cboxs_user if self.interface=='USUARIO' else self.xrel_cboxs_test, 1/2, 'w')

        else: #Se self.inds_setas = [0, 0]
            
            frame_masters = [self.frame_plots, self.frame_exprs]

            self.frame_plots.config(height = (1 - rely_frame_dado - self.ymrel_frames_dados - self.arel_frame_exprs - self.yrel_frame)*alt_jan_pxls,
                                    width = lar_frame_graf)
            self.frame_exprs.config(height = (self.arel_frame_exprs)*alt_jan_pxls)
            self.frame_exprs.place(relx = relx_frame_plots, 
                                   rely = 1 - self.arel_frame_exprs - self.yrel_frame)

            self.frame_inpgr.place_forget()
            self.campo_cb.esconder()

        self.frame_plots.place(relx = relx_frame_plots, 
                               rely = rely_frame_plots,
                               anchor = 'nw')
        self.frame_inpgr.config(bg = 'black')
        
        if self.atualizar:
            
            for widget in self.frame_leg.winfo_children(): widget.destroy()
            self.frame_leg.config(height=0)
            self.frame_leg.place_forget()
            self.campo_inpgr.esconder()
            self.bot_salvar.place_forget()  
            self.DelayAnimac(frame_masters, 0, [])

        threading.Thread(target = lambda: self.GerarDados(), daemon=True).start()

    def AtualizarLeg(self, evento = None):

        key = tuple(tuple(vals) for vals in self.est_log_cb_salvos)
        seletor = self.campo_inpgr.widgets(Combobox)[0]

        if key in self.val_sel[self.inds_setas[1]]: self.val_sel[self.inds_setas[1]][key] = self.ancs[seletor.get()]
        else: self.val_sel[self.inds_setas[1]] = self.val_sel[self.inds_setas[1]] | {key: ('ne', (1, 1))}
        
        self.GerarDados(evento)

    def DelayAnimac(self, frame_masters, num_pontos, lista_lars_lbl): #ESSE MÉTODO CRIA UMA ANIMAÇÃO DE DELAY ENQUANTO OS DADOS ESTÃO SENDO GERADOS

        for i, frame in enumerate(frame_masters):
            
            for widget in frame.winfo_children(): 
                
                if type(widget)!=Label: widget.destroy()

            msg_delay = self.msg_delay[self.inds_setas[0]][0 if self.inds_setas[0] else self.inds_setas[1]][i] + num_pontos*'.'
            self.labels_delay[i].config(text=msg_delay)

            if num_pontos==0: lista_lars_lbl.insert(0, self.labels_delay[i].winfo_reqwidth())

            self.labels_delay[i].place(x = (frame.cget('width') - lista_lars_lbl[-1-i])/2 - frame.cget('bd') - frame.cget('highlightthickness'), rely = 0.5, anchor='w')

        num_pontos = (num_pontos + 1)%4

        self.id_animac = janela.after(500, lambda: self.DelayAnimac(frame_masters, num_pontos, lista_lars_lbl))

    def GerarDados(self, evento = None): #ESSE MÉTODO ACESSA O MATPLOTLIB PARA GERAR OS GRÁFICOS, EXPRESSÕES E DIAGRAMAS

        figs_salvas = self.figs_salvas[self.inds_setas[0]][self.inds_setas[1]] #Acessando figuras salvas através dos índices das setas
        self.lim_scroll = [] #(Re)inicializando variável limites do eixos do evento scroll
        self.args_eixos = {} #Inicializando dicionário contendo argumentos dos eixos
        self.ponto_graf = {} #(Re)nicializando variável self.ponto_graf como None

        if self.inds_setas==[0, 0]: #se os índices das setas forem zero, uma expressão é gerada 
            
            key = 0 #A chave de acesso em figs_salvas é zero
            val_bool = key in figs_salvas #Se a chave estiver em figs_salvas val_bool armazena True, caso contrário armazena False
            
            if val_bool:
                
                dados_gerados = {
                                    self.frame_plots: figs_salvas[key][0],
                                    self.frame_exprs: figs_salvas[key][1]
                                }

            else:

                dados_gerados = {
                                    self.frame_plots: [
                                                        ((self.resultado.FigsExprs(0)[0], True), #Argumentos da figura
                                                        #Argumentos do canvas
                                                        ([Canvas, 0, 0], [0, 0, self.frame_plots.cget('width'), self.frame_plots.cget('height'), 'nw']),
                                                        #Eventos
                                                        {"<Enter>": lambda event,
                                                                           args_fig_ttip = [0, 0.5, 's', 'n'], 
                                                                           fig_ttip = self.resultado.FigToolTip([self.inds_setas[0], 
                                                                                                                self.frame_plots.id[1], 
                                                                                                                self.inds_setas[1]]): 
                                                                           self.ExibirToolTip((event, Widget), 
                                                                                              args_fig_ttip, 
                                                                                              fig_ttip = fig_ttip),
                                                        "<Leave>": self.ApagarToolTip})
                                                    ],
                                    self.frame_exprs: [
                                                        ((self.resultado.FigsExprs(0)[1], True), #Argumentos da figura
                                                        #Argumentos do canvas
                                                        ([Canvas, 0, 0], [0, 0, self.frame_exprs.cget('width'), self.frame_exprs.cget('height'), 'nw']),
                                                        #Eventos
                                                        {"<Enter>": lambda event, 
                                                                           args_fig_ttip = [0, 0.12, 's', 'n'], 
                                                                           fig_ttip = self.resultado.FigToolTip([self.inds_setas[0], 
                                                                                                                self.frame_exprs.id[1], 
                                                                                                                self.inds_setas[1]]): 
                                                                           self.ExibirToolTip((event, Widget), 
                                                                                              args_fig_ttip, 
                                                                                              fig_ttip = fig_ttip),
                                                        "<Leave>": self.ApagarToolTip})
                                                    ]
                                }
        
        else: #Caso contrário, se um ou ambos os índíces forem diferentes de zero

            key = tuple(tuple(vals) for vals in self.est_log_cb_salvos) #A chave de acesso em figs_salvas é o estado lógico dos checkboxes                
            val_bool = key in figs_salvas #Se a chave estiver em figs_salvas val_bool armazena True, caso contrário armazena False

            if self.inds_setas[0]: #Se o primeiro índice das setas for maior que zero

                if val_bool: #Se val_bool for True, os dados são buscados em self.figs_salvas

                    dados_figs_expr, dados_figs_graf, dados_figs_leg = figs_salvas[key] #Dados das figuras salvas
                    fig_graf = dados_figs_graf[0][0][0] #Figura salva dos gráficos
                    figs_leg = [dados_fig[0][0] for dados_fig in dados_figs_leg] #Figuras salvas da legenda

                    dados_gerados = {
                                        self.frame_exprs: [
                                                            ((dados_fig[0][0], 
                                                              i==(len(figs_leg)-1 if self.ind_leg==-1 or self.ind_leg>=len(figs_leg) else self.ind_leg)),)
                                                            + dados_fig[1:]
                                                            for i, dados_fig in enumerate(dados_figs_expr)
                                                        ],
                                        self.frame_plots: [ 
                                                            ((dados_figs_graf[0][0][0], self.atualizar),)
                                                            + dados_figs_graf[0][1:]
                                                        ],
                                        self.frame_leg: [
                                                            ((dados_fig[0][0], self.atualizar),)
                                                            + dados_fig[1:] for dados_fig in dados_figs_leg
                                                        ]
                                    }

                else: #Se val_bool for False, os dados são gerados

                    fig_graf = self.resultado.FigGraf(self.inds_setas[1], self.est_log_cb_salvos, self.dados_eixos) #Gerando figura dos gráficos
                    figs_exp = self.resultado.FigsExprs(self.inds_setas[0]) #Gerando figuras das expressões
                    figs_leg = self.resultado.FigsLeg() #Gerando figuras das legendas

                    dados_gerados = {
                                        self.frame_exprs: [
                                                                ((fig_expr, i==len(figs_exp)-1), #Argumentos da figura
                                                                 ([Canvas, 0, i], [0, 0, self.frame_exprs.cget('width'), self.frame_exprs.cget('height'), 'nw']), #Argumentos do canvas
                                                                 #Eventos
                                                                 {"<Enter>": lambda event,
                                                                                    args_fig_ttip = [0, 0.15, 's', 'n'],
                                                                                    fig_ttip = self.resultado.FigToolTip([self.inds_setas[0], 
                                                                                                                          self.frame_exprs.id[1]]):
                                                                                    self.ExibirToolTip((event, Widget), args_fig_ttip, fig_ttip=fig_ttip),
                                                                  "<Leave>": self.ApagarToolTip})
                                                                 
                                                                for i, fig_expr in enumerate(figs_exp)
                                                            ],
                                        self.frame_plots: [
                                                                ((fig_graf, True), #Argumentos da figura
                                                                 ([Canvas, 1, 0], [0, 0, self.frame_plots.cget('width'), self.frame_plots.cget('height'), 'nw']), #Argumentos do canvas
                                                                 #Eventos
                                                                 {"motion_notify_event": lambda event,
                                                                                                fig = fig_graf,
                                                                                                args_fig_ttip = ([self.inds_setas[0], self.frame_plots.id[1], 1], 
                                                                                                                 [0, 0.02, 'center', 'n']):
                                                                                                self.EventoMPL(event, fig, args_fig_ttip)})
                                                            ],
                                        self.frame_leg: [
                                                                ((fig, True), #Argumentos da figura
                                                                 #Argumentos do canvas
                                                                 ([Canvas, 2, i], [0, 
                                                                                   i*(fig.get_figheight()*fig.dpi + self.mrel_boxes_leg*lar_jan_pxls), 
                                                                                   fig.get_figwidth()*fig.dpi, 
                                                                                   fig.get_figheight()*fig.dpi,
                                                                                   'nw']),
                                                                 #Eventos
                                                                 {"<Enter>": lambda event,
                                                                                    args_fig_ttip = [0, 0, 's', 'nw'],
                                                                                    fig_ttip = self.resultado.FigToolTip([self.inds_setas[0], 
                                                                                                                          self.frame_leg.id[1], 
                                                                                                                          0, 
                                                                                                                          i]):
                                                                                    self.ExibirToolTip((event, Widget), args_fig_ttip, fig_ttip=fig_ttip),
                                                                  "<Leave>": self.ApagarToolTip,
                                                                  "<ButtonPress-1>": lambda event, 
                                                                                            fig = fig: 
                                                                                            self.PressObj(event, fig),
                                                                  "<ButtonRelease-1>": lambda event, 
                                                                                              fig = fig: 
                                                                                              self.SoltarObj(event, fig)})

                                                                for i, fig in enumerate(figs_leg)
                                                            ]
                                    }

                eixos_graf = fig_graf.get_axes()[0] #Objeto axes da figura do gráfico
                x_min, x_max = eixos_graf.get_xlim() #Extraindo limites do eixo x
                y_min, y_max = eixos_graf.get_ylim() #Extraindo limites do eixo y

                esc = {'x': {0: [], 1: []}, 'y': {0: [], 1: []}}

                for lin in eixos_graf.get_lines():

                    gid = lin.get_gid()

                    if gid != None and gid[0] == self.resultado.gid_marc_eixos: esc[gid[1]][gid[2]].append(gid[3])

                x_majti = Decimal(esc['x'][0][1]) - Decimal(esc['x'][0][0])
                x_minti = Decimal(esc['x'][1][1]) - Decimal(esc['x'][1][0])
                y_majti = Decimal(esc['y'][0][1]) - Decimal(esc['y'][0][0])
                y_minti = Decimal(esc['y'][1][1]) - Decimal(esc['y'][1][0])

                for i, el in enumerate(self.campo_inpgr.widgets(Entry)):

                    el.delete(0, "end")
                    el.insert(0, [self.expr.String(x_min, x_majti), 
                                  self.expr.String(x_max, x_majti),
                                  x_majti, 
                                  x_minti, 
                                  self.expr.String(y_min, y_majti),
                                  self.expr.String(y_max, y_majti),
                                  y_majti,
                                  y_minti][i])

                if self.atualizar:
    
                    if len(figs_leg)>1: #se self.atualizar for True e o número de figuras da legenda for maior que 1

                        if key not in self.val_sel[self.inds_setas[1]]: self.AtualizarLeg()
                            
                        val_sel = self.val_sel[self.inds_setas[1]][key]
                        self.campo_inpgr.widgets(Combobox)[0].set({v: k for k, v in self.ancs.items()}[val_sel])
                        [x_min_px, y_min_px], [x_max_px, y_max_px] = eixos_graf.transData.transform([[x_min, y_min], [x_max, y_max]]) #Convertendo os limites dos eixos em pixels
                        lar_fig_graf, alt_fig_graf = fig_graf.get_figwidth()*fig_graf.dpi, fig_graf.get_figheight()*fig_graf.dpi #Calculando largura e altura da figura
                        lar_bd_frame_plot = self.frame_plots.cget('bd') + self.frame_plots.cget('highlightthickness') #Largura da borda do frame do gráfico
                        x_leg = self.frame_plots.winfo_x() + lar_bd_frame_plot + (x_min_px + val_sel[1][0]*(x_max_px - x_min_px))*(self.frame_plots.cget('width') - 2*lar_bd_frame_plot)/lar_fig_graf #Calculando coordenada x do frame da legenda
                        y_leg = self.frame_plots.winfo_y() + lar_bd_frame_plot + (alt_fig_graf - y_min_px - val_sel[1][1]*(y_max_px - y_min_px))*(self.frame_plots.cget('height') - 2*lar_bd_frame_plot)/alt_fig_graf #Calculando coordenada y do frame da legenda
                        lar_bd_frame_leg = self.frame_leg.cget('bd') + self.frame_leg.cget('highlightthickness') #Largura da borda do frame da legenda
                        self.frame_leg.config(width = figs_leg[0].get_figwidth()*figs_leg[0].dpi + 2*lar_bd_frame_leg, 
                                              height = len(figs_leg)*figs_leg[0].get_figheight()*figs_leg[0].dpi + (len(figs_leg)-1)*self.mrel_boxes_leg*lar_jan_pxls + 2*lar_bd_frame_leg) #Alterando argumentos do frame da legenda
                        self.frame_leg.place(x = x_leg, 
                                             y = y_leg, 
                                             anchor = val_sel[0]) #Posicionando frame da legenda

                        if self.dados_eixos == len(self.campo_inpgr.widgets(Entry))*['']: self.campo_inpgr.esconder([9])
                        else: self.campo_inpgr.recuperar()
    
                    else: 
                        
                        if self.dados_eixos == len(self.campo_inpgr.widgets(Entry))*['']: self.campo_inpgr.esconder([9, 10])
                        else: self.campo_inpgr.esconder([10])
                
            else: #Se o primeiro índice das setas é igual a zero, um diagrama de energias é gerado

                if val_bool: dados_gerados = {self.frame_plots: figs_salvas[key][0]} #Se val_bool for True, os dados do diagrama são buscados em self.figs_salvas
                else:

                    fig_diag = self.resultado.FigDiag(self.est_log_cb_salvos) #Figura do diagrama

                    dados_gerados = {self.frame_plots: [
                                                            ((fig_diag, True), #Argumentos da figura
                                                             ([Canvas, 1, 0], [0, 0, self.frame_plots.cget('width'), self.frame_plots.cget('height'), 'nw']), #Argumentos do canvas
                                                             #Eventos
                                                             {"motion_notify_event": lambda event,
                                                                                            fig = fig_diag,
                                                                                            args_fig_ttip = ([self.inds_setas[0], self.frame_plots.id[1], self.inds_setas[1]],
                                                                                                              [0, 0.02, 's', 'n']):
                                                                                            self.EventoMPL(event, fig, args_fig_ttip)})
                                                        ]
                                    }

        if evento == None: janela.after(0, lambda: self.ExibirDados(dados_gerados, key))

    def ExibirDados(self, dados, key): #ESSE MÉTODO FAZ CONEXÃO ENTRE O TKINTER E O MATPLOTLIB PARA EXIBIR OS DADOS NA TELA

        self.frame_inpgr.config(bg = '#010a1c')
        self.campo_inpgr.posicionar(0.5, 0.5, 'center')
        self.campo_inpgr.cor('#010a1c')

        if self.id_animac: janela.after_cancel(self.id_animac)

        for (master, figs_dados) in dados.items():

            for figs in figs_dados:

                args_fig, args_canvas, eventos = figs #Argumentos da figura, argumentos do canvas e eventos

                if args_fig[1]:

                    x_cfig, y_cfig, lar_cfig, alt_cfig, anc = args_canvas[1] #argumentos do canvas
                    canvas_dados = FigureCanvasTkAgg(args_fig[0], master = master) #canvas dados
                    canvas_fig = canvas_dados.get_tk_widget() #canvas da figura
                    canvas_fig.config(**self.canvas_args, 
                                      bg = self.cor_frame, 
                                      width = lar_cfig, 
                                      height = alt_cfig) #Atualizando canvas
                    canvas_fig.place(x = x_cfig, 
                                     y = y_cfig, 
                                     anchor = anc)  #Posicionando canvas no frame       
                    canvas_fig.id = [args_canvas[0], [True, True], []] #Atribuindo id ao canvas
                    
                    for evento, chamada in eventos.items(): 
                        
                        if evento in self.eventos_tk: canvas_fig.bind(evento, chamada) #Se o evento for do tkinter, o evento é atribuido ao canvas através do método bind
                        else: args_fig[0].canvas.mpl_connect(evento, chamada) #Se o evento for do matplotlib, o evento é atribuido à figura através do método mpl_connect

                else: pass

        self.figs_salvas[self.inds_setas[0]][self.inds_setas[1]] = self.figs_salvas[self.inds_setas[0]][self.inds_setas[1]] | {key: list(dados.values())} #Adicionando dados ao dicionário de figs salvas

    def ValBoolNum(self, string): #ESSE MÉTODO VERIFICA SE UMA STRING PODE SER CONVERTIDA NUM NÚMERO

        try:

            float(string)  #Tenta converter a string para float

            return True #Se converter retorna True
        
        except ValueError: return False #Caso não converter, ocorre um TypeError e retorna False
    
    def Calcular(self):

        #Dados de entrada (input)

        try:

            self.dados = tuple(
                                [Rational(el.get()) if self.ValBoolNum(el.get()) else el.get() for el in self.campo_input.widgets(Entry)]
                              ) if self.interface=='USUARIO' else self.dados_demo
            self.dados_spin, self.dados_inter = self.dados[0:2], self.dados[2:4]
            
            if '' in self.dados: raise ValueError("Preencha todos os campos!")
            else:
                
                erros = []
                condicoes = sum([

                    [isinstance(dado, Rational) and 4*float(dado)%2==0 and 0<float(dado)%2<=self.spin_limit for dado in self.dados_spin],
                    [isinstance(dado, Rational) and dado>=0 for dado in self.dados_inter]
                
                ], [])

                if all(condicoes):

                    self.inds_setas = [min(self.inds_dados_entr), min(sum(self.inds_dados_entr[min(self.inds_dados_entr)], ()))]
                    self.ind_leg = -1 #(Re)inicializando índice da legenda
                    self.atualizar = True #(Re)inicializando variável exibir legenda
                    self.resultado = Resultados(self.dados_spin, self.dados_inter) #Criando instância da classe Resultados
                    self.label_J, self.label_inters = self.resultado.bools_J, self.resultado.conj_inters #(Re)inicializando variáveis self.label_J e self.label_inters
                    self.labels_cb = list((self.label_inters | self.label_J).values())[:0:-1] #Lista de títulos para os checkboxes
                    self.lbls_cb_abrev = tuple(label[0][0] for label in self.labels_cb) #Lista de títulos abreviados para os checkboxes
                    self.txt_tool_tip[Canvas]['oval'] = [((f"{label[0][1]}", f"Marcar {label[0][0]}"), (f"{label[0][1]}", f"Desmarcar {label[0][0]}")) for label in self.labels_cb] #Adicionando títulos dos checkboxes à lista de tooltips
                    self.est_log_cb = [[False, True], (len(self.label_inters)-1)*[False] + [True]] #(Re)inicializando varíavel "global" self.self.est_log_cb
                    self.est_log_cb_salvos = copy.deepcopy(self.est_log_cb) #O estado lógico dos checkboxes é guardado sempre que a função Calcular é chamada
                    self.figs_salvas = [[{}, {}], len(self.tits_setas[1][1])*[{}]]
                    self.val_sel = len(self.tits_setas[1][1])*[{}]
                    self.dados_eixos = 8*['']
                    if self.campo_cb != None: self.campo_cb.esconder()
                    if self.frame_leg != None: self.frame_leg.place_forget()
                    self.tool_tip, self.id_delay = None, None #Inicializando variáveis self.tool_tip e self.id_delay
                    self.dados_but = [] #(Re)inicializando lista de parâmetros do gráfico do evento "button_press_event"
                    self.ElementosDados() #Criando elementos dependentes
                    self.AtualizarWidgets() #Atualizando widgets

                else:

                    str_dados = [self.tits_input[i][:-2].lower() for i in range(len(condicoes)) if not condicoes[i]]
                    erros.append(f'Condições não satisfeitas para {' e '.join([', '.join(str_dados[:-1]), str_dados[-1]])}!')
                    raise ValueError('\n\n'.join(erros))
         
        except ValueError as ve: messagebox.showerror("Erros:", f"{ve}")

    def Plotar(self, arg):

        key = tuple(tuple(vals) for vals in self.est_log_cb_salvos)
        self.atualizar = True #Exibir e ativar a legenda sempre que a função Plotar é chamada

        if arg == ('campo_inpgr', 'command'): 
            
            del self.figs_salvas[self.inds_setas[0]][self.inds_setas[1]][key]
            self.dados_eixos = len(self.campo_inpgr.widgets(Entry))*['']
            self.AtualizarWidgets() #Atualizando interface

        else:

            if self.est_log_cb == self.est_log_cb_salvos: 

                try:

                    self.dados_eixos = [
                                            float(el.get()) 
                                            if self.ValBoolNum(el.get()) else el.get() 
                                            for el in self.campo_inpgr.widgets(Entry)
                                        ]

                    if '' in self.dados_eixos: raise ValueError("Preencha todos os campos!")
                    else: 
                        
                        del self.figs_salvas[self.inds_setas[0]][self.inds_setas[1]][key]
                        self.AtualizarWidgets() #Atualizando interface

                except ValueError as ve: messagebox.showerror("Erros:", f"{ve}")

            else: 
                
                self.dados_eixos = len(self.campo_inpgr.widgets(Entry))*['']
                self.est_log_cb_salvos = copy.deepcopy(self.est_log_cb) #O estado lógico dos checkboxes é guardado sempre que a função Plotar é chamada
                self.AtualizarWidgets() #Atualizando interface

    def SalvarFigura(self):

        ind = 0 if self.inds_setas == [0, 1] else 1
        fig = self.figs_salvas[self.inds_setas[0]][self.inds_setas[1]][tuple(tuple(vals) for vals in self.est_log_cb_salvos)][ind][0][0][0]
        eixo = fig.get_axes()[0]
        canvas_widget = fig.canvas.get_tk_widget()

        nome_arq = (
                        f"{str(self.inds_setas[1] + 1) + ' - ' if self.inds_setas[0] else ''}{
                           self.tits_setas[1][self.inds_setas[0]][self.inds_setas[1]].replace(' ', '_')
                          }_{'_'.join([txt[0][0] for i, txt in enumerate(self.labels_cb + [
                           self.label_inters[self.dados_inter]]) 
                          if list(chain.from_iterable(self.est_log_cb_salvos))[i]]
                          ).replace(' > 0','p').replace(' < 0','n').replace(' + ', '+')}.jpg"
                    )
        caminho = filedialog.asksaveasfilename(
        
                    title = self.tit_pad_arq,
                    defaultextension = self.ext_pad_arq,
                    initialfile = nome_arq,
                    filetypes= [
        
                        ("Imagem JPEG", "*.jpg"),
                        ("Imagem PNG", "*.png"),
                        ("Todos os arquivos", "*.*")
                    ]
                )
        
        if not caminho: return

        pontos = {}

        for txt in fig.findobj(match=Text):

            id = txt.get_gid()

            if type(id) == int:

                renderer = fig.canvas.get_renderer()
                bbox = txt.get_window_extent(renderer)
                pos_px = [bbox.x0, bbox.y0, bbox.x1, bbox.y1][id]
                pontos[id] = pos_px

        if len(pontos) == 2:

            pontos[2] = eixo.transData.transform((eixo.get_xlim()[1], 0))[0]
            pontos[3] = eixo.transData.transform((0, eixo.get_ylim()[1]))[1]

        #Obtendo parâmetros do canvas

        alt_canvas = canvas_widget.winfo_height() #Altura do Canvas
        x_canvas = canvas_widget.winfo_rootx() #Posição x do canvas
        y_canvas = canvas_widget.winfo_rooty() #Posição y do canvas

        # Coordenadas da região a capturar

        x1, y1 = x_canvas + pontos[0] - self.mar_cap, y_canvas + alt_canvas - pontos[3] - self.mar_cap #Ponto superior esquerdo
        x2, y2 = x_canvas + pontos[2] + self.mar_cap, y_canvas + alt_canvas - pontos[1] + self.mar_cap #Ponto inferior direito

        imagem = ImageGrab.grab(bbox=(x1, y1, x2, y2))

        # JPEG não suporta transparência

        if caminho.lower().endswith((".jpg", ".jpeg")):
            imagem = imagem.convert("RGB")

        imagem.save(caminho)

class Campo:

    def __init__(self, frame, id_canvas, enc, args_objs): #ESSE MÉTODO CRIA OS CAMPOS PARA INTERAÇÃO DO USUÁRIO COM A INTERFACE GRÁFICA

        self.enc = enc
        self.canvas_args = { #Argumentos do construtor Canvas
        
            'bd': 0,
            'highlightthickness': 0
        }
        
        self.canvas_campo = Canvas(frame, 
                                   bg = frame.cget('bg'),
                                   **self.canvas_args) #Criando canvas do campo
        self.canvas_campo.id = id_canvas #id do canvas
        self.PosicionarObjs(self.GerarSeq(args_objs))

    def PosicionarObjs(self, seq_canvas):

        self.canvas_campo.config(width = 0,
                                 height = 0) #Atualizando dimensão do canvas do campo
        max_lar_canvas, max_alt_canvas = 0, 0

        for num, canvas_els in seq_canvas:

            lar_canvas, alt_canvas = canvas_els.winfo_reqwidth(), canvas_els.winfo_reqheight()
            max_lar_canvas, max_alt_canvas = max([max_lar_canvas, lar_canvas]), max([max_alt_canvas, alt_canvas])

        for num, canvas_els in seq_canvas:

            lar_canvas, alt_canvas = canvas_els.winfo_reqwidth(), canvas_els.winfo_reqheight()
            dim_campo = int(self.canvas_campo.cget(self.enc))

            if self.enc == "width": x, y, nova_lar, nova_alt = dim_campo, max_alt_canvas/2, dim_campo + lar_canvas, max_alt_canvas
            else:
                 
                 if type(canvas_els.winfo_children()[0]) == Button: x, y, nova_lar, nova_alt = (max_lar_canvas - lar_canvas)/2, dim_campo + alt_canvas/2, max_lar_canvas, dim_campo + alt_canvas
                 else: x, y, nova_lar, nova_alt = max_lar_canvas - lar_canvas, dim_campo + alt_canvas/2, max_lar_canvas, dim_campo + alt_canvas
            
            self.canvas_campo.config(width = nova_lar,
                                     height = nova_alt) #Atualizando dimensão do canvas do campo
            canvas_els.place(x = x, 
                             y = y, 
                             anchor = 'w') #Posicionando os canvas dos elementos sobre o canvas do campo
        
    def GerarSeq(self, 
                 args_els, 
                 args_el = (), 
                 lista_canvas_els = []): #ESSE MÉTODO CRIA UMA SEQUÊNCIA ALTERNADA DE TEXTOS E ELEMENTOS 

        if type(args_els)==dict: #se args_objs for um dicionário, ele contém os argumentos dos objetos a serem criados

            for args in args_els: 

                args_el_atual = args_el + args #Argumentos do objeto vigente
                args_els_ints = args_els[args] #Argumentos dos objetos abaixo na hierarquia

                lista_canvas_els = self.GerarSeq(args_els_ints, 
                                                 args_el_atual, 
                                                 lista_canvas_els) #Lista de canvas dos elementos

        else: #Caso contrário, args_objs é uma tupla contendo a posição do objeto na sequência

            nomes_args = [['idcanvas', 'parcanvas'], #Grupo 1: argumentos do canvas
                          ['classe', 'tipo', 'caracter', 'parobj'], #Grupo 2: argumentos do objeto
                          ['labels', 'parlabel', 'indtxt'], #Grupo 3: argumento da label
                          ['arel', 'lrel'], #Grupo 4
                          ['mreltxtobj', 'mrelobjtxt'], #Grupo 5
                          ['pos', 'ang'], #Grupo 6
                          ['eventos']] #Grupo 7

            num_cv_els = lista_canvas_els[-1][0] if lista_canvas_els else 0
            args_el = sorted(args_el + (args_els,), key = lambda arg: sum(nomes_args, []).index(arg[0])) #Argumentos do objeto
            args_canvas, args_obj, args_lbl, args_drel_obj, args_mrel_obj, args_disp_obj, args_func = [[arg_el[1] for arg_el in args_el if arg_el[0] in nomes]
                                                                                                        for nomes in nomes_args] #Grupos de argumentos do objeto 
            alt_obj, lar_obj = round(args_drel_obj[0]*alt_jan_pxls), round(args_drel_obj[-1]*lar_jan_pxls) #Altura e largura do objeto a ser criado
            m_lbl_el, m_el_lbl = [arg*lar_jan_pxls for arg in args_mrel_obj] #Texto do objeto, referência de margem da label e margens entre a label e o elemento gráfico
            
            canvas_els = Canvas(self.canvas_campo, 
                                width = 0,
                                height = alt_obj,
                                bg = self.canvas_campo.cget('bg'), 
                                **self.canvas_args) #Criando canvas para os elementos
            canvas_els.id = [[dict(args_el)[arg_id] if arg_id in sum(nomes_args, []) else arg_id for arg_id in args_canvas[0]], [True, True], args_disp_obj[0]]

            if args_lbl[0][args_lbl[2]]=='': lar_lbl = 0 #se o texto da label for vazio, a largura é zero
            else: #caso contrário,

                label = Label(canvas_els, 
                                text = args_lbl[0][args_lbl[2]], 
                                **dict(args_lbl[1])) #Criando label do checkbox i
                fonte = tkFont.Font(font = label.cget("font"))
                largura_texto = fonte.measure(max(label.cget('text').split("\n"), key=len))
                altura_linha = fonte.metrics("linespace")
                lar_lbl = largura_texto + 2*label.cget("padx")
                alt_lbl = altura_linha*label.cget('text').count("\n") + altura_linha + 2*label.cget("pady")
                label.place(x = m_el_lbl if self.enc == 'width' and num_cv_els else 0,
                            width = lar_lbl, 
                            height = alt_lbl, 
                            anchor = 'w') #Posicionando label do checkbox i

                if args_func:

                    for evento, chamada in args_func[0][0]: label.bind(evento, chamada) #Atribuindo evento ao campo de digitação

            lar_canvas_els = (self.enc == 'width' and num_cv_els != 0)*m_el_lbl + lar_lbl + m_lbl_el + lar_obj #Largura do canvas dos elementos

            if args_obj[0] in [Entry, Button, Combobox]: #se a classe do objeto for Entry ou Button

                descr = args_obj[0] #Descrição do objeto

                if descr==Entry: widget = Entry(canvas_els, **dict(args_obj[-1]))
                elif descr==Button: widget = Button(canvas_els, **dict(args_obj[-1])) #Criando campo de digitação
                else: widget = Combobox(canvas_els, **dict(args_obj[-1]))

                if args_func:

                    for evento, chamada in args_func[0][1]: widget.bind(evento, chamada) #Atribuindo evento ao campo de digitação

                widget.place(x = lar_canvas_els - lar_obj, 
                                y = alt_obj/2, 
                                width = lar_obj, 
                                height = alt_obj, 
                                anchor = 'w') #Posicionando campo de digitação

            else: #caso contrário, se a classe do objeto for Canvas

                descr = tuple(args_obj[:2]) #Descrição do objeto
                tags = tuple(f'{tag}{args_lbl[2]}' for tag in args_obj[-1][-1][1]) #Tags do objeto

                if descr[1] in ['oval', 'rectangle']: #se o tipo for oval ou rectangle

                    if args_obj[-2]=='regular': alt_obj = lar_obj #Largura do objeto
                    
                    x_sup, y_sup = lar_canvas_els - lar_obj, 0 #Coordenadas do ponto esquerdo superior do checkbox em pixels
                    x_inf, y_inf = lar_canvas_els, alt_obj #Coordenadas do ponto direito inferior do checkbox em pixels  

                    if descr[1]=='oval': canvas_els.create_oval(x_sup, y_sup, x_inf, y_inf, **dict(args_obj[-1][:-1]), tags = tags) #se for oval, o elemento é criado através do método create_oval
                    else: canvas_els.create_rectangle([x_sup, y_sup, x_inf, y_inf], **dict(args_obj[-1][:-1]), tags = tags) #se for rectangle, o elemento é criado através do método create_rectangle

                else: #caso contrário, se o tipo for polígono

                    if args_obj[-2]=='regular': med_obj = 3**(1/2)*lar_obj/2 #Altura do objeto
                    x_0, y_0 = lar_canvas_els - lar_obj/2, 0 #Coordenadas do pivô do objeto
                    pontos_0 = [(x_0 - lar_obj/2, y_0 + med_obj/2), 
                                (x_0 + lar_obj/2, y_0 + med_obj/2), 
                                (x_0, y_0 - med_obj/2)] #Pontos do objeto quando o ângulo é zero
                    pontos_rot = [] #Inicializando lista de pontos com o objeto rotacionado
                    ang_rad = math.radians(args_disp_obj[1]) #Ângulo em radiano
                    cos_ang, sen_ang = math.cos(ang_rad), math.sin(ang_rad) #Cosseno e seno do ângulo

                    for ponto in pontos_0:

                        x, y = ponto[0] - x_0, ponto[1] - y_0 #Coordenadas do ponto inicial em relação ao pivô
                        x_rot, y_rot = x*cos_ang - y*sen_ang + x_0, x*sen_ang + y*cos_ang + y_0 #Coordenadas do ponto rotacionado 
                        pontos_rot.append((x_rot, y_rot)) #Adicionando ponto rotacionado à lista

                    min_y = min([p[1] for p in pontos_rot])
                    pontos_rot = [(p[0], p[1] - min_y) for p in pontos_rot]
                    alt_obj = max([abs(p1[1] - p2[1]) for p1, p2 in product(pontos_rot, pontos_rot)])
                    canvas_els.create_polygon(pontos_rot, **dict(args_obj[-1][:-1]), tags = tags) #Criando seta

                if args_func:

                    for evento, chamada in args_func[0][1][1]:
                        
                        list_par = inspect.signature(chamada).parameters
                        args_vazios = {}
                        if "canvas" in list_par: args_vazios["canvas"] = self.canvas_campo
                        if "inds_log" in list_par: args_vazios["inds_log"] = [args_lbl[2]]
                        nova_chamada = partial(chamada, **args_vazios)
                        canvas_els.tag_bind(f'{args_func[0][1][0]}{args_lbl[2]}', evento, nova_chamada) #Atribuindo evento ao checkbox

            if lar_lbl != 0: label.place(y = alt_obj/2)
            canvas_els.config(width = lar_canvas_els,
                              height = alt_obj + (self.enc != 'width')*m_el_lbl) #Atualizando comprimento do canvas
            lista_canvas_els = sorted(lista_canvas_els + [(num_cv_els + 1, canvas_els)], key = lambda canvas: canvas[1].id[-1]) #Adicionando o canvas à lista de canvas do campo

        return lista_canvas_els

    def posicionar(self, relx, rely, anc):

        self.canvas_campo.place(relx = relx, 
                                rely = rely, 
                                anc = anc)

    def esconder(self, grupo_obj = None):

        canvas_vis = []

        if grupo_obj == None: self.canvas_campo.place_forget()
        else:

            for i, canvas_int in enumerate(self.canvas_campo.winfo_children()):

                if i + 1 not in grupo_obj: canvas_vis.append((i + 1, canvas_int))
                canvas_int.place_forget()

        self.PosicionarObjs(canvas_vis)

    def recuperar(self):

        seq_canvas = [(i + 1, canvas_int) for i, canvas_int in enumerate(self.canvas_campo.winfo_children())]
        seq_canvas = sorted(seq_canvas, key = lambda canvas: canvas[1].id[-1])
        self.PosicionarObjs(seq_canvas)

    def cor(self, cor):

        self.canvas_campo.configure(bg = cor)

        for canvas_int in self.canvas_campo.winfo_children():

            canvas_int.configure(bg = cor)

            for el in canvas_int.winfo_children():

                if type(el) == Label: el.configure(bg = cor)

    def widgets(self, tipo_el = None):

        objs = []

        for canvas_int in self.canvas_campo.winfo_children():

            if tipo_el == Canvas: objs.append(canvas_int)
            else:

                for el in canvas_int.winfo_children():

                    if tipo_el == None or (type(tipo_el) == tuple and Label in tipo_el and type(el) in tipo_el): objs.append(canvas_int.winfo_children())
                    else: 
                        
                        if type(el) == tipo_el: objs.append(el)

        return objs
