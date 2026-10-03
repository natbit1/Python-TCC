#IMPORTANDO MÓDULOS E BIBLIOTECAS

#IMPORTANDO MÓDULOS E BIBLIOTECAS

from sympy.core.numbers import Rational
from tkinter import Tk, messagebox, Frame, Canvas, Button, Label, Entry, Widget
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.colors import to_hex
from functools import partial
from expressoes import Expressoes
from resultados import Resultados
import tkinter.font as tkFont
import numpy as np
import tkinter
import math
import threading
import copy
import inspect

class Interface:

    #AQUI TEMOS ALGUNS ATRIBUTOS PARA CONFIGURAÇÃO E AJUSTE DA INTERFACE GRÁFICA

    def __init__(self, interface, inds_dados_entr={0: [(0, 1)], 1: [(0, 5)]}):
        
        if type(inds_dados_entr)==list: self.inds_dados_entr = {inds_dados_entr[0]: [2*(inds_dados_entr[1],)]}  
        else:
            
            i_in, inter_j = list(inds_dados_entr.items())[0]
            self.inds_dados_entr = {i_in: [inter_j]} if len(inds_dados_entr)==1 and type(inter_j)==tuple else inds_dados_entr #Índices dos dados a serem exibidos na interface

        self.interface = interface
        self.janela = Tk()
        self.expr = Expressoes()

        fator_tela = 0.898 #Porcentagem visível da altura da tela (sem a barra de tarefas do Windows)

        lar_tela_pxls = self.janela.winfo_screenwidth() #Largura da tela em pixels
        alt_tela_pxls = self.janela.winfo_screenheight() #Altura da tela em pixels

        self.lar_jan_pxls = int(lar_tela_pxls) #Largura da janela em pixels
        self.alt_jan_pxls = int(fator_tela*alt_tela_pxls) #Altura da janela em pixels

        tit_jan = "Cálculo das propriedades de um sistema de dímeros de spins" + " (modo DEMO)" if interface=="DEMO" else ""
        
        self.janela.title(tit_jan)
        self.janela.configure(background = '#211954')
        self.janela.geometry(str(self.lar_jan_pxls) + "x" + str(self.alt_jan_pxls))
        self.janela.resizable(False, False)

        ajust_hor_tela = -int(alt_tela_pxls)//90

        self.janela.geometry("+{}+{}".format(ajust_hor_tela, 0))

        self.dados_demo = (Rational('1/2'), Rational('1/2'), Rational('0'), Rational('0')) #Dados de entrada para o modo DEMO (s1, s2, a, b)
        self.spin_limit = 1 #Limite para o valor dos spins
        self.inter_limit = 10 #Limite para o valor das interações
        
        #PARÂMETROS DE AJUSTE DOS FRAMES

        self.xrel_frame = 0.01 #Margem dos frames em relação às laterais da janela
        self.yrel_frame = 0.01 #Margem dos frames superior e inferior em relação ao topo e a base da janela
        self.mrel_frames_dados = 0.005 #Margem entre os frames de dados
        self.mrel_frames_setas = 0.001 #Margem relativa entre os frames das setas
        self.arel_frame_input = 0.060 #Altura relativa do frame do input
        self.arel_frame_setas = 0.040 #Altura relativa do frame das setas
        self.arel_frame_exprs = 0.160 #Altura relativa do frame das expressões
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
        self.tits_input = ("s1: ", "s2: ", "a: ", "b: ") #Títulos do frame de input
        self.tits_setas = [ #Títulos dos frames das setas

            [["Distribuição de energia", "Propriedades termodinâmicas"]], 
            [["Hamiltoniano", "Diagrama de energias"], [list(self.expr.simbols.values())[i][1] for i in range(6)]] 
        ]

        self.txt_tool_tip = { #Textos tooltip

            Entry: [
                
                ("Spin 1", 
                f"Entre com o valor do spin 1 (múltiplo de 1/2 e até {self.spin_limit})"),
                ("Spin 2", 
                f"Entre com o valor do spin 2 (múltiplo de 1/2 até {self.spin_limit})"),
                ("Intensidade da interação Zeeman como um múltiplo da constante de troca", 
                f"Entre com um valor para a interação Zeeman (de 0 a {self.inter_limit})"),
                ("Intensidade da interação dipolar como um múltiplo da constante de troca", 
                f"Entre com um valor para a interação dipolar (de 0 a {self.inter_limit})")
            ],

            Canvas: {
                
                "polygon":

                    [    
                        ("", "Voltar"), 
                        ("", "Avançar")
                    ]

            }
        }
        self.font_tool_tip = 'verdana' #Fonte do texto da tool tip
        self.tam_tool_tip = 8 #Tamanho do texto da tool tip
        self.delay_tool_tip = 600 #Tempo de delay em milissegundos para exibir a tool tip
        self.msg_delay = [ #Mensagem de carregamento dos dados

            [["Gerando expressão"], ["Plotando diagrama"]],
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
        self.lrel_entr = 0.03 #Largura relativa das entradas
        self.arel_entr = 0.55 #Altura relativa das entradas
        self.xrel_input = 0.01 #Posição do campo do input
        self.xrel_cboxs_user = 0.38 #Posição do campo dos checkboxes no modo usuário
        self.xrel_cboxs_test = 0.02 #Posição do campo dos checkboxes no modo teste
        self.mrel_lbl_entr = 0.00 #margem relativa das labels em relação à respectiva entrada
        self.mrel_entr_lbl = 0.015 #margem relativa entre a entrada e a label seguinte

        #PARÂMETROS DE AJUSTE DOS BOTÕES

        self.lrel_bot = 0.075 #Largura relativa dos botões do input
        self.arel_bot = 0.55 #Altura relativa dos botões do input
        self.bd_int_bot = 0.0025 #Largura relativa da borda interna dos botões
        self.cor_bot = 'white' #Cor dos botões
        self.txt_bots = ["Calcular", "Plotar"] #Texto dos botões
        self.cor_txt_bot = 'black' #Cor do texto dos botões
        self.mrel_el_bot = 0.025 #Margem relativa do botão em relação ao último elemento do campo 

        #PARÂMETROS DE AJUSTE DOS CHECKBOXES

        self.campo_cb = False #Inicializando variável do campo dos checkboxes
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
        self.arel_bar = 0.6 #Altura relativa da barra vertical

        #PARÂMETROS DE AJUSTE DAS SETAS

        self.lrel_seta = 0.012 #Largura relativa das setas
        self.mrel_setas = 0.175 #Margem relativa entre as setas
        self.cor_bd_ext_seta = '#6c788c' #Cor da borda externa das setas
        self.lrel_bd_ext_seta = 0.001 #Largura relativa da borda externa das setas
        self.cor_setas = 'white' #Cor normal das setas
        self.cor_setas_press = '#bdbdbd' #Cor das setas quando pressionadas
        self.yrel_seta_press = 0.002 #Deslocamento relativo vertical das setas quando pressionadas

        #PARÂMETROS DE AJUSTE DA LEGENDA

        self.mrel_leg_x = 0.038 #Margem relativa da legenda em relação ao eixo x do gráfico
        self.mrel_leg_y = 0.950 #Margem relativa da legenda em relação ao eixo y do gráfico
        self.anc_frame_leg = 'nw' #Âncora do frame da legenda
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

        #ARGUMENTOS DOS CONSTRUTORES

        self.frame_args = { #Argumentos do construtor Frame

            'master': self.janela,
            'bd': self.lrel_bd_int_fram*self.lar_jan_pxls,
            'bg': self.cor_frame,
            'highlightbackground': self.cor_bd_ext_fram,
            'highlightcolor': self.cor_foc_be_fram,
            'highlightthickness': self.lrel_bd_ext_fram*self.lar_jan_pxls,
            'width': (1 - 2*self.xrel_frame)*self.lar_jan_pxls
        }

        self.canvas_args = { #Argumentos do construtor Canvas

            'bd': 0,
            'bg': self.cor_frame,
            'highlightthickness': 0
        }

        self.seta_args = { #Argumentos das setas

            'fill': self.cor_setas, 
            'outline': self.cor_bd_ext_seta, 
            'width': self.lrel_bd_ext_seta*self.lar_jan_pxls, 
            'tags': ('seta',)
        }

        self.txt_input_args = { #Argumentos do texto dos campos

            'bg': self.cor_fd_tits,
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

            'bd': self.bd_int_bot*self.lar_jan_pxls, 
            'bg': self.cor_bot, 
            'fg': self.cor_txt_bot, 
            'font': ('verdana', 8, 'bold')
        }

        #ÂNCORAS DE POSICIONAMENTO DOS ELEMENTOS

        self.ancs = {
            
            'nw': (0, 0), 'n': (0.5, 0), 'ne': (1, 0),
            'w': (0, 0.5), 'center': (0.5, 0.5), 'e': (1, 0.5),
            'sw': (0, 1), 's': (0.5, 1), 'se': (1, 1)
        }

        #EVENTOS

        self.eventos_tk = ["<Enter>", "<Leave>", "<ButtonPress-1>", "<ButtonRelease-1>", "<Button-1>"]
        self.eventos_mpl = ["motion_notify_event", "scroll_event", "button_press_event", "button_release_event"]

        #EVENTOS DOS ELEMENTOS

        self.eventos_entr = { #Eventos da entrada

            '<Enter>': lambda event, args_ttip=[0, 0.02, 'sw', 'nw']: self.ExibirToolTip((event, Widget), args_ttip),
            '<Leave>': self.ApagarToolTip
        }

        self.eventos_setas = { #Eventos das setas
            
            '<Enter>': lambda event, args_ttip=[0, 0.02, 's', 'n']: self.ExibirToolTip((event, Widget), args_ttip),
            '<Leave>': self.ApagarToolTip,
            '<ButtonPress-1>': lambda event: self.PressObj(event),
            '<ButtonRelease-1>': lambda event: self.SoltarObj(event)
        }

        self.eventos_cb = { #Eventos dos checkboxes

            '<Enter>': lambda event, args_ttip=[0, 0.02, 's', 'nw']: self.ExibirToolTip((event, Widget), args_ttip),
            '<Leave>': self.ApagarToolTip,
            '<Button-1>': lambda event, canvas, inds_log: self.SelecionarCB(event, canvas, inds_log)
        }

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

        rely_frame_exprs = self.yrel_frame + self.arel_frame_input + self.mrel_frames_dados #Posição vertical do frame das expressões

        self.frame_input = Frame(**self.frame_args, height = self.arel_frame_input*self.alt_jan_pxls) #Frame do campo input
        self.frame_input.place(relx = self.xrel_frame, rely = self.yrel_frame, anchor='nw') #Posicionando frame do input
        self.frames_select = [Frame(**self.frame_args, height = self.arel_frame_setas*self.alt_jan_pxls) for i in range(2)] #Frame dos campos de setas

        self.frame_exprs = Frame(**self.frame_args, height = (1 - rely_frame_exprs - self.yrel_frame)*self.alt_jan_pxls) #Frame das expressões
        self.frame_exprs.id = ('dados', 0) #id do frame das expressões
        self.frame_exprs.place(relx = self.xrel_frame, rely = rely_frame_exprs, anchor='nw') #Posicionando frame das expressões
        
        self.frame_plots = Frame(**self.frame_args, height = 0) #Frame dos gráficos e diagramas
        self.frame_plots.id = ('dados', 1) #id do frame dos gráficos e diagramas
        
        #LABELS

        self.label_tool_tip = Label(master=self.janela, text='', justify='left', font=(self.font_tool_tip, self.tam_tool_tip)) #Label da tooltip
        self.labels_delay = [Label(master=[self.frame_exprs, self.frame_plots][i], text='', **self.txt_delay_args) for i in range(2)] #Labels do delay

        #CAMPOS DE CONTROLE
        
        for i, frame in enumerate(self.frames_select):

            val_bool = len(self.inds_dados_entr)==1 and len(list(self.inds_dados_entr.values())[0])==1 and len(set(list(self.inds_dados_entr.values())[0][0]))==1

            args_setas = {(('parcanvas', tuple(self.canvas_args.items())), #Dicionário de argumentos para o campo das setas
                           ('classe', Canvas),
                           ('tipo', 'polygon'), 
                           ('parobj', tuple((self.seta_args | ({'fill': self.corp_cb_dstv} if val_bool else {})).items())), 
                           ('idcanvas', ('classe', 'tipo', 'indtxt')), 
                           ('caracter', 'regular'), 
                           ('drel', self.lrel_seta), 
                           ('labels', ('', ' ')), 
                           ('parlabel', tuple(self.txt_input_args.items())), 
                           ('refmar', 'center'), 
                           ('mreltxtobj', self.mrel_setas/2), 
                           ('mrelobjtxt', self.mrel_setas/2), 
                           ('eventos', ((), ('seta', () if val_bool else tuple(self.eventos_setas.items()))))):
                         {(('indtxt', 0), 
                           ('ang', -90)): ('pos', 0), 
                                          (('indtxt', 1), 
                                           ('ang', 90)): ('pos', 1)}
                        }

            campo_setas = self.Campo(frame, ('campo_setas', i), args_setas) #Criando o campo das setas
            campo_setas.place(relx = 0.5, rely=0.5, anchor='center') #Posicionando o campo das setas no respectivo frame

        if self.interface=='USUARIO':

            args_input = { #Dicionário de argumentos para o campo do input
            
                (('parcanvas', tuple(self.canvas_args.items())),
                 ('idcanvas', ('classe', 'indtxt')), 
                 ('parlabel', tuple(self.txt_input_args.items())),           
                 ('refmar', 'w')): {
                                        (('classe', Entry), 
                                         ('arel', self.arel_entr), 
                                         ('lrel', self.lrel_entr), 
                                         ('labels', self.tits_input),
                                         ('parobj', tuple(self.entr_args.items())),
                                         ('mreltxtobj', self.mrel_lbl_entr), 
                                         ('mrelobjtxt', self.mrel_entr_lbl), 
                                         ('eventos', (tuple(self.eventos_entr.items()), tuple(self.eventos_entr.items())))): {(('indtxt', i),): ('pos', i) 
                                        for i in range(len(self.tits_input))}, 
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
                
            self.campo_input = self.Campo(self.frame_input, ('campo_input', 0), args_input) #Criando o campo do input
            self.campo_input.place(relx = self.xrel_input, rely = 0, anchor='nw') #Posicionando o campo input no respectivo frame
        
        else: self.Calcular()
        
        self.janela.mainloop()

    def ElementosDados(self): #ESSE MÉTODO CRIA OS ELEMENTOS DA INTERFACE GRÁFICA QUE DEPENDEM DOS DADOS DO USUÁRIO

        #FRAMES

        self.frame_tool_tip = Frame(master=self.janela, 
                                    bd=0, 
                                    highlightthickness=0, 
                                    width=0, 
                                    height=0)
        self.frame_leg = Frame(master=self.janela,
                               bg=self.cor_frame_leg,
                               highlightbackground = self.cor_be_fra_leg,
                               highlightcolor=self.cor_foc_be_leg,
                               highlightthickness = self.lrel_be_fra_leg*self.lar_jan_pxls, 
                               bd=self.mrel_leg_frame*self.lar_jan_pxls,
                               width=0, 
                               height=0)
        self.frame_leg.id = ('leg', 1) #Atribuindo id ao frame das legendas

        #CAMPOS DE CONTROLE

        args_cbs = { #Construindo dicionário de argumentos para criar o campo dos checkboxes

            (('parcanvas', tuple(self.canvas_args.items())), 
             ('parlabel', tuple(self.txt_input_args.items())),
             ('refmar', 'w')): {
                (('classe', Canvas),): {
                    (('tipo', 'oval'), 
                     ('caracter', 'regular'), 
                     ('parobj', (('fill', 'white'), ('tags', ('oval', 'ext')))),
                     ('idcanvas', ('classe', 'tipo', 'indtxt', False)), 
                     ('labels', self.lbls_cb_abrev), 
                     ('drel', self.drel_checkbox),  
                     ('mreltxtobj', self.mrel_lbl_cb), 
                     ('eventos', (tuple(self.eventos_cb.items()), ('oval', tuple(self.eventos_cb.items()))))): {
                         (('mrelobjtxt', self.mrel_cb_lbl),): {
                            (('indtxt', 0),): ('pos', 0), 
                            (('indtxt', 1),): ('pos', 1)
                            }|({
                            (('indtxt', i),): ('pos', i + 1) for i in range(3, len(self.lbls_cb_abrev))
                            } if len(self.lbls_cb_abrev)>3 else {})
                    }|({
                         (('mrelobjtxt', self.mrel_bar_lbl), ('indtxt', 2)): ('pos', 3)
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
                 ('labels', ('',)),
                 ('parobj', tuple((self.botao_args | {'text': self.txt_bots[1], 'command': self.Plotar}).items())), 
                 ('mreltxtobj', self.mrel_el_bot), 
                 ('mrelobjtxt', 0), 
                 ('indtxt', 0)): ('pos', len(self.lbls_cb_abrev) + 1)
            }
        }

        self.campo_cb = self.Campo(self.frame_input, ('campo_input', 1), args_cbs) #Criando campo dos checkboxes
        self.SelecionarCB('', self.campo_cb, [1]) #Marcando o segundo checkbox

    def Campo(self, frame, id_canvas, args_objs): #ESSE MÉTODO CRIA OS CAMPOS PARA INTERAÇÃO DO USUÁRIO COM A INTERFACE GRÁFICA

        canvas_campo = Canvas(frame, width = 0, height = frame.cget('height') - 2*(frame.cget('bd') + frame.cget('highlightthickness')), **self.canvas_args) #Criando canvas do campo
        canvas_campo.id = id_canvas #id do canvas

        for canvas_els in self.GerarSeq(canvas_campo, args_objs, (), []):
            
            canvas_els.place(x=canvas_campo.cget('width'), y=0, anchor='nw') #Posicionando os canvas dos elementos sobre o canvas do campo
            nova_largura = int(canvas_campo.cget('width')) + canvas_els.winfo_reqwidth() #Nova largura do canvas do campo
            canvas_campo.config(width=nova_largura) #Atualizando largura do canvas do campo
        
        return canvas_campo
    
    def GerarSeq(self, canvas_campo, args_els, args_el, lista_canvas_els): #ESSE MÉTODO CRIA UMA SEQUÊNCIA ALTERNADA DE TEXTOS E ELEMENTOS GRÁFICOS

        if type(args_els)==dict: #se args_objs for um dicionário, ele contém os argumentos dos objetos a serem criados

            for args in args_els: 

                args_el_atual = args_el + args #Argumentos do objeto vigente
                args_els_ints = args_els[args] #Argumentos dos objetos abaixo na hierarquia

                lista_canvas_els = self.GerarSeq(canvas_campo, args_els_ints, args_el_atual, lista_canvas_els) #Lista de canvas dos elementos

        else: #Caso contrário, args_objs é uma tupla contendo a posição do objeto na sequência

            nomes_args = [['idcanvas', 'parcanvas'], #Grupo 1: argumentos do canvas
                          ['classe', 'tipo', 'caracter', 'parobj'], #Grupo 2: argumentos do objeto
                          ['labels', 'parlabel', 'indtxt'], #Grupo 3: argumento da label
                          ['drel', 'arel', 'lrel'], #Grupo 4
                          ['refmar', 'mreltxtobj', 'mrelobjtxt'], #Grupo 5
                          ['pos', 'ang'], #Grupo 6
                          ['eventos']] #Grupo 7
            
            args_el = sorted(args_el + (args_els,), key = lambda arg: sum(nomes_args, []).index(arg[0])) #Argumentos do objeto
            args_canvas, args_obj, args_lbl, args_drel_obj, args_mrel_obj, args_disp_obj, args_func = [[arg_el[1] for arg_el in args_el if arg_el[0] in nomes]
                                                                                                        for nomes in nomes_args] #Grupos de argumentos do objeto 
            
            canvas_els = Canvas(canvas_campo, width = 0, height = canvas_campo.winfo_reqheight(), **dict(args_canvas[1])) #Criando canvas para os elementos
            canvas_els.id = [[dict(args_el)[arg_id] if arg_id in sum(nomes_args, []) else arg_id for arg_id in args_canvas[0]], [True, True], args_disp_obj[0]]

            alt_frame, lar_frame = canvas_campo.master.cget('height'), canvas_campo.master.cget('width') #Extraindo altura e largura do frame do campo

            alt_obj, lar_obj = round(args_drel_obj[0]*alt_frame), round(args_drel_obj[-1]*lar_frame) #Altura e largura do objeto a ser criado
            ref_mar, m_lbl_el, m_el_lbl = args_mrel_obj[0:1] + [arg*lar_frame for arg in args_mrel_obj[1:]] #Texto do objeto, referência de margem da label e margens entre a label e o elemento gráfico

            m1, m2 = (m_el_lbl, m_lbl_el) if args_disp_obj[0] else (0, (args_lbl[0][args_lbl[2]]!='')*m_lbl_el) #Margens dos objetos em relação ao texto
            alt_canvas_els = canvas_els.winfo_reqheight() #Altura do canvas dos elementos

            if args_lbl[0][args_lbl[2]]=='': lar_lbl = 0 #se o texto da label for vazio, a largura é zero
            else: #caso contrário,

                label = Label(canvas_els, text=args_lbl[0][args_lbl[2]], **dict(args_lbl[1])) #Criando label do checkbox i
                fonte = tkFont.Font(font=label.cget("font"))
                largura_texto = fonte.measure(max(label.cget('text').split("\n"), key=len))
                altura_linha = fonte.metrics("linespace")
                lar_lbl = largura_texto + 2*label.cget("padx")
                alt_lbl = altura_linha*label.cget('text').count("\n") + altura_linha + 2*label.cget("pady")
                label.place(x = m1, y = alt_canvas_els/2, width = lar_lbl, height = alt_lbl, anchor=ref_mar) #Posicionando label do checkbox i
                lar_lbl = (ref_mar!='center')*lar_lbl #Obtendo a largura da label

                if args_func:

                    for evento, chamada in args_func[0][0]: label.bind(evento, chamada) #Atribuindo evento ao campo de digitação

            lar_canvas_els = m1 + lar_lbl + m2 + lar_obj #Largura do canvas dos elementos
            canvas_els.config(width = lar_canvas_els) #Atualizando comprimento do canvas

            if args_obj[0] in [Entry, Button]: #se a classe do objeto for Entry ou Button

                descr = args_obj[0] #Descrição do objeto

                if descr==Entry: widget = Entry(canvas_els, **dict(args_obj[-1]))
                else: widget = Button(canvas_els, **dict(args_obj[-1])) #Criando campo de digitação

                if args_func:

                    for evento, chamada in args_func[0][1]: widget.bind(evento, chamada) #Atribuindo evento ao campo de digitação

                widget.place(x = (lar_canvas_els - lar_obj), rely = 1/2, width = lar_obj, height = alt_obj, anchor='w') #Posicionando campo de digitação

            else: #caso contrário, se a classe do objeto for Canvas

                alt_obj = lar_obj if args_obj[-2]=='regular' else alt_obj #Altura do objeto
                descr = tuple(args_obj[:2]) #Descrição do objeto
                tags = tuple(f'{tag}{args_lbl[2]}' for tag in args_obj[-1][-1][1]) #Tags do objeto

                if descr[1] in ['oval', 'rectangle']: #se o tipo for oval ou rectangle
                    
                    x_sup, y_sup = lar_canvas_els - lar_obj, (alt_canvas_els - alt_obj)/2 #Coordenadas do ponto esquerdo superior do checkbox em pixels
                    x_inf, y_inf = lar_canvas_els, (alt_canvas_els + alt_obj)/2 #Coordenadas do ponto direito inferior do checkbox em pixels  

                    if descr[1]=='oval': canvas_els.create_oval(x_sup, y_sup, x_inf, y_inf, **dict(args_obj[-1][:-1]), tags=tags) #se for oval, o elemento é criado através do método create_oval
                    else: canvas_els.create_rectangle([x_sup, y_sup, x_inf, y_inf], **dict(args_obj[-1][:-1]), tags=tags) #se for rectangle, o elemento é criado através do método create_rectangle

                else: #caso contrário, se o tipo for polígono

                    alt_obj=3**(1/2)*lar_obj/2 if args_obj[-2]=='regular' else alt_obj #Altura do objeto
                    x_0, y_0 = lar_canvas_els-lar_obj/2, alt_canvas_els/2 #Coordenadas do pivô do objeto
                    pontos_0 = [(x_0 - lar_obj/2, y_0 + alt_obj/2), (x_0 + lar_obj/2, y_0 + alt_obj/2), (x_0, y_0 - alt_obj/2)] #Pontos do objeto quando o ângulo é zero
                    pontos_rot = [] #Inicializando lista de pontos com o objeto rotacionado
                    ang_rad = math.radians(args_disp_obj[1]) #Ângulo em radiano
                    cos_ang, sen_ang = math.cos(ang_rad), math.sin(ang_rad) #Cosseno e seno do ângulo

                    for ponto in pontos_0:

                        x, y = ponto[0] - x_0, ponto[1] - y_0 #Coordenadas do ponto inicial em relação ao pivô
                        x_rot, y_rot = x*cos_ang - y*sen_ang + x_0, x*sen_ang + y*cos_ang + y_0 #Coordenadas do ponto rotacionado 
                        pontos_rot.append((x_rot, y_rot)) #Adicionando ponto rotacionado à lista

                    canvas_els.create_polygon(pontos_rot, **dict(args_obj[-1][:-1]), tags=tags) #Criando seta

                if args_func:

                    for evento, chamada in args_func[0][1][1]: 
                        
                        list_par = inspect.signature(chamada).parameters
                        args_vazios = {}
                        if "canvas" in list_par: args_vazios["canvas"] = canvas_campo
                        if "inds_log" in list_par: args_vazios["inds_log"] = [args_lbl[2]]
                        nova_chamada = partial(chamada, **args_vazios)
                        canvas_els.tag_bind(f'{args_func[0][1][0]}{args_lbl[2]}', evento, nova_chamada) #Atribuindo evento ao checkbox

            lista_canvas_els = sorted(lista_canvas_els + [canvas_els], key = lambda canvas: canvas.id[-1]) #Adicionando o canvas à lista de canvas do campo

        return lista_canvas_els

    def ExibirToolTip(self, evento, args_ttip, txt_ttip=None, fig_ttip=None): #ESSE MÉTODO GERA UMA TOOLTIP QUANDO O CURSOR DO MOUSE PASSA POR CIMA DOS ELEMENTOS
        
        widget = evento[0].widget if type(evento[0])==tkinter.Event else evento[0].canvas.get_tk_widget() #Widget algo
        id_widget = widget.id if type(widget)==Canvas else widget.master.id #id do canvas

        mxrel, myrel, anc_obj, anc_ttip = args_ttip #Argumentos da tool tip
        anc = self.ancs[anc_obj]
        x_widget, y_widget = widget.winfo_rootx(), widget.winfo_rooty() - self.janela.winfo_rooty() + self.janela.winfo_y() #Coordenadas do widget em pixels na janela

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

        if fig_ttip==None: #Se houver um objeto Figure para a tooltip

            if txt_ttip==None:

                textos = self.txt_tool_tip #Textos da tooltip
                for arg in id_widget[0]: textos = textos[arg] #O texto da tooltip é buscado através do id do widget
                texto = textos[type(widget)!=Label]

            else: texto = txt_ttip

            self.tool_tip = self.label_tool_tip #A variável self.tool_tip guarda o objeto Label da tooltip
            self.tool_tip.config(text=texto) #Atualizando objeto Label

        else:

            for widget in self.frame_tool_tip.winfo_children(): widget.destroy() #Limpando o widget
            self.tool_tip = self.frame_tool_tip #A variável self.tool_tip guarda o objeto Frame da tool tip onde será plotada a figura
            self.tool_tip.lift() #Colocando a tool tip acima de todos os widgets da janela
            lar_fig, alt_fig, res_fig = fig_ttip.get_figwidth(), fig_ttip.get_figheight(), fig_ttip.dpi #Obtendo a largura, altura e resolução da figura
            self.tool_tip.config(width=lar_fig*res_fig, height=alt_fig*res_fig) #Tornando as dimensões do frame iguais às da figura
            canvas_tool_tip = FigureCanvasTkAgg(fig_ttip, master=self.tool_tip) #Criando instância de FigureCanvasTkAgg para fazer conexão do matplotlib com o tkinter
            canvas_tool_tip.get_tk_widget().place(relx=0, rely=0, relwidth=1, relheight=1) #Posicionando canvas sobre o frame

        #Se o segundo argumento do id do widget for True, a variável self.id_delay recebe um id ao agendar o evento da tooltip

        if id_widget[1][type(widget)!=Label]: self.id_delay = self.janela.after(self.delay_tool_tip, lambda: self.tool_tip.place(x = x_widget + mxrel*self.lar_jan_pxls, 
                                                                                                             y = y_widget + myrel*self.alt_jan_pxls, 
                                                                                                             anchor=anc_ttip))
        else: self.id_delay = None #Caso contrário, se for False a variável self.id_delay recebe o valor None

    def ApagarToolTip(self, evento): #ESSE MÉTODO APAGA A TOOLTIP QUANDO O CURSOR DO MOUSE SAI DOS ELEMENTOS

        if self.id_delay is not None: #Se self.id_delay armazenar um id de evento

            self.janela.after_cancel(self.id_delay) #O evento é cancelado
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
                         self.resultado.gid_tra_graf_y]
        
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

                elif gid[0] in nomes_objs_pt: self.ponto_graf[gid] = obj_mpl #Se o objeto for um ponto ou linhas tracejadas
                else: #Se o objeto for um traço da escala

                    if gid[1]=='x': absc = absc | {gid[2]} #Conjunto das abscissas
                    else: orde = orde | {gid[2]} #Conjunto das ordenadas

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

                        for i, nome in enumerate(nomes_objs_pt[2:]):
                            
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
                                        txt_ttip,
                                        fig_ttip)
                    
                    break
                        
                else: #Se o cursor do mouse não estiver sobre uma curva ou sobre uma linha de nível

                    #Os pontos, as linhas tracejadas e a tool tip são escondidos 
                    
                    if self.ponto_graf: 
                        
                        for i, nome in enumerate(nomes_objs_pt[2:]): self.ponto_graf[(nome, gid[1])].set_visible(False)
                        evento.canvas.draw_idle()
                        
                    self.ApagarToolTip('')

            match evento.name:

                case "motion_notify_event": #EVENTO 1

                    if self.dados_but:

                        (x0_min, x0_max), (y0_min, y0_max) = self.lim_scroll #Limites padrão os eixos
                        (x0_in, y0_in), (x_min_in, x_max_in, y_min_in, y_max_in) = self.dados_but #Dados da variável self.dados_but

                        #Calculando novo limite mínimo para o eixo x
                        x_min_novo = max(x0_min, min(x_max_lin - x_max + x_min, x_min_in + x0_in - x_c))
                        #Calculando novo limite máximo para o eixo x
                        x_max_novo = min(x_max_lin, max(x0_max, x_max_in + x0_in - x_c))
                        #Calculando novo limite mínimo para o eixo y
                        y_min_novo = y_min_in + y0_in - y_c
                        #Calculando novo limite máximo para o eixo y
                        y_max_novo = y_max_in + y0_in - y_c
                        eixos.set_xlim(x_min_novo, x_max_novo) #Alterando limites do eixo x
                        eixos.set_ylim(y_min_novo, y_max_novo) #Alterando limites do eixo y

                        self.resultado.MarcGraf(eixos, self.args_eixos) #Alterando escala dos eixos

                        evento.canvas.draw_idle() #Atualizando canvas

                case "scroll_event": #EVENTO 2

                    #Armazenando limites-padrão dos eixos no primeiro scroll
                    if not self.lim_scroll: self.lim_scroll = [(x_min, x_max), (y_min, y_max)]

                    (x0_min, x0_max), (y0_min, y0_max) = self.lim_scroll #Limites-padrão

                    var_x0 = x0_max - x0_min #Variação dos limites-padrão do eixo x
                    var_y0 = y0_max - y0_min #Variação dos limites-padrão do eixo y
 
                    #Criando variáveis auxiliares para redução/amplificação do gráfico
                    X_max, X_min, Y_max, Y_min = (x_c, x_c, y_c, y_c) if evento.step>=0 else (x_max, x_min, y_max, y_min)

                    var_x_min = evento.step*self.esc_graf*(X_max - x_min) #Variação do limite mínimo do eixo x
                    var_x_max = evento.step*self.esc_graf*(x_max - X_min) #Variação do limite máximo do eixo x
                    var_y_min = evento.step*self.esc_graf*(Y_max - y_min) #Variação do limite mínimo do eixo y
                    var_y_max = evento.step*self.esc_graf*(y_max - Y_min) #Variação do limite máximo do eixo y

                    esc_x_max = (x_max_lin - x_min_lin)/var_x0 #Escala máxima do eixo x
                    esc_y_max = (y_max_lin - y_min_lin)/var_y0 #Escala mínima do eixo y

                    #Se a escala do eixo x ultrapassar os limites mínimo ou máximo, as variações dos limites são zeradas,
                    #porém o limite máximo de x é recalculado para que não ultrapasse o limite

                    if not 1/10 <= ((x_max - var_x_max) - (x_min + var_x_min))/var_x0 <= esc_x_max: 
                        
                        var_x_min, var_x_max = 0, x_max - x_max_lin
                        var_y_min, var_y_max = 0, 0

                    x_min_novo = max(x0_min, x_min + var_x_min) #Calculando novo limite mínimo para x
                    x_max_novo = min(x_max_lin, x_max - var_x_max) #Calculando novo limite máximo para x

                    y_min_novo = y_min + var_y_min #Calculando novo limite mínimo para y
                    y_max_novo = y_max - var_y_max #Calculando novo limite máximo para y

                    var_x = x_max_novo - x_min_novo #Variação dos limites de x
                    var_y = y_max_novo - y_min_novo #Variação dos limites de y

                    eixos.set_xlim(x_min_novo, x_max_novo) #Alterando limites do eixo x
                    eixos.set_ylim(y_min_novo, y_max_novo) #Alterando limites do eixo y

                    #Ordem de grandeza da escala máxima
                    ord_esc_max = 10**math.ceil(math.log10(max(esc_x_max, esc_y_max)))

                    for eixo, var, var_0 in zip(['x', 'y'], 
                                                [var_x, var_y], 
                                                [var_x0, var_y0]):

                        esc = var/var_0 #Escala atual
                        marg = 10**(math.floor(math.log10(esc)) - 2) #Margem de tolerância
                        ord_0 = 10**math.floor(math.log10(var_0)) #Ordem de grandeza da variação padrão
                        divs = [ord_0, ord_0/10] #Divisões de escala
                        #Divisores da ordem de grandeza da escala máxima
                        divs_var_eixo = [j for j in range(2, ord_esc_max+1) if 10%j==0]

                        for i, div in enumerate(divs_var_eixo):

                            if i<len(divs_var_eixo)-1:
                                
                                #Se a escala estiver entre o inverso de um divisor e o inverso do divisor seguinte
                                
                                if 1/divs_var_eixo[i+1]<esc + marg<=1/divs_var_eixo[i]: 
                                    
                                    divs.append(ord_0/(10*div)) #Adiciona ord_0/(10*div) à lista
                                    break

                                #Se a escala estiver entre um divisor o divisor seguinte
                                elif divs_var_eixo[i]<=esc + marg<divs_var_eixo[i+1]:
                                    
                                    #Adiciona o valor div*ord_0/10 à lista
                                    divs[:] = sorted(divs[:-1] + [div*ord_0/10], reverse=True)
                                    break

                                else: pass
                            
                            else:

                                #Se a escala for igual ao inverso do último divisor, adiciona ord_0/(10*div) à lista
                                if esc + marg==1/divs_var_eixo[i]: divs.append(ord_0/(10*div))
                                #Se a escala for igual ao último divisor, adiciona div*ord_0/10 à lista
                                elif esc + marg==divs_var_eixo[i]: divs[:] = sorted(divs[:-1] + [div*ord_0/10], reverse=True)
                                else: pass

                        self.args_eixos[eixo] = divs #Adicionando lista de divisões ao dicionário

                    self.resultado.MarcGraf(eixos, self.args_eixos) #Alterando escala dos eixos
                    evento.canvas.draw_idle() #Atualizando canvas

                case "button_press_event": #EVENTO 3

                    if evento.button==1: #Se pressionar o botão esquerdo
                        
                        #Armazena os limites-padrão dos eixos na variável self.lim_scroll
                        if not self.lim_scroll: self.lim_scroll = [(x_min, x_max), (y_min, y_max)]
                        #Armazena a posição e os limites atuais na variável self.dados_but
                        self.dados_but = [(x_c, y_c), (x_min, x_max, y_min, y_max)]

                    if evento.button==2: #Se pressionar o botão do meio
                    
                        if self.lim_scroll:

                            (x_min, x_max), (y_min, y_max) = self.lim_scroll #Obtém os limites-padrão dos eixos

                            eixos.set_xlim(x_min, x_max) #Altera os limites do eixo x para padrão
                            eixos.set_ylim(y_min, y_max) #Altera os limites do eixo y para padrão

                            self.resultado.MarcGraf(eixos) #Coloca a escala-padrão
                            self.args_eixos = {} #Limpa o dicionário args_eixos

                case "button_release_event": #EVENTO 4
                    
                    self.dados_but = [] #Limpando a lista self.dados_but
                    evento.canvas.draw_idle() #Atualizando canvas          

    def SelecionarCB(self, evento, canvas_campo, inds_vals): #ESSE MÉTODO REGE A PARTE LÓGICA DOS CHECKBOXES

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

                for canvas_cb in canvas_campo.winfo_children():

                    id_cb = canvas_cb.find_withtag(f'ext{val}')

                    if id_cb and canvas_cb.id[0][2]==val: coords_cbs.append(canvas_cb.coords(id_cb[0]))
                    else: pass

            self.MarcarCB(canvas_campo, sorted(val_log_alvo), sorted(coords_cbs))

    def MarcarCB(self, canvas_campo, inds_vals, coords_cbs): #ESSE MÉTODO CRIA UMA MARCAÇÃO NOS CHECKBOXES QUANDO SELECIONADOS

        for canvas_obj in canvas_campo.winfo_children():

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
                            raio_circ_int = round(self.drel_circ_int*self.lar_jan_pxls/2) #raio do círculo interno

                            canvas_obj.create_oval(centro_cb_x - raio_circ_int, 
                                                   centro_cb_y - raio_circ_int, 
                                                   centro_cb_x + raio_circ_int, 
                                                   centro_cb_y + raio_circ_int, 
                                                   fill=self.corp_circ_int, 
                                                   tags=(f'oval{canvas_obj.id[0][2]}', f'int{canvas_obj.id[0][2]}')) #Criando círculo interno do checkbox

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
                    
    def PressObj(self, evento, fig=None): #ESSE MÉTODO ALTERA UM OBJETO CANVAS QUANDO PRESSIONADO
        
        canvas_alvo = evento.widget #canvas que contém a seta pressionada
        id_canvas = canvas_alvo.id #id do canvas

        if self.id_delay is not None:

            self.janela.after_cancel(self.id_delay)
            self.id_delay = None

        if self.id_animac: self.janela.after_cancel(self.id_animac)

        if canvas_alvo.id[0][1]=='polygon':

            canvas_alvo.itemconfig(id_canvas[0][2], fill=self.cor_setas_press)  # Muda a cor do triângulo ao pressionar
            canvas_alvo.move(id_canvas[0][2], 0, self.yrel_seta_press*self.alt_jan_pxls)  # Move o triângulo ligeiramente para baixo

        else: 
            
            self.cor_fig_leg = to_hex(fig.get_facecolor()) #Guardando a cor padrão da figura
            fig.set_facecolor(self.cor_box_press) #Alterando cor da figura
            fig.canvas.draw() #Atualizando figura

    def SoltarObj(self, evento, fig=None): #ESSE MÉTODO ATUALIZA A INTERFACE QUANDO O ELEMENTO É SOLTO
            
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
            canvas_alvo.move(id_canvas[0][2], 0, -self.yrel_seta_press*self.alt_jan_pxls)  #Move o triângulo de volta para cima
        
            self.exib_leg = True #Exibe a legenda

        else: 
            
            fig.set_facecolor(self.cor_fig_leg) #Alterando a cor da figura para padrão
            fig.canvas.draw() #Atualizando figura
            self.ind_leg = id_canvas[0][2] #índice da legenda
            self.exib_leg = False #Não gera a legenda uma vez que ela já está gerada
        
        self.AtualizarWidgets()

    def AtualizarWidgets(self): #ESSE MÉTODO POSICIONA E MODIFICA AS ÁREAS DE EXIBIÇÃO À MEDIDA QUE O USUÁRIO NAVEGA NA INTERFACE 
        
        for i, frame in enumerate(self.frames_select):

            rely_frame = self.arel_frame_input + self.yrel_frame + self.mrel_frames_setas + i*(self.arel_frame_setas + self.mrel_frames_setas)
            
            frame.place(relx = self.xrel_frame, rely = rely_frame)
            label = frame.winfo_children()[0].winfo_children()[1].winfo_children()[0]
            label.config(text=self.tits_setas[i][i*self.inds_setas[0]][self.inds_setas[i]])
            label.place_configure(width=label.winfo_reqwidth(), height=label.winfo_reqheight())

        rely_frame_exprs = rely_frame + self.arel_frame_setas + self.mrel_frames_dados

        if self.inds_setas[0] or self.inds_setas[1]: #Se self.inds_setas = [1, >0] ou [0, 1]

            frame_masters = [self.frame_plots]
            
            if self.inds_setas[1] and not self.inds_setas[0]: #Se self.inds_setas = [0, 1]
                
                if self.est_log_cb[0]==[True, True]: self.SelecionarCB('', self.campo_cb, [0])
                else:

                    if len(self.est_log_cb[1])==4 and self.est_log_cb[1][1:3]==[True, True]: self.SelecionarCB('', self.campo_cb, [4])

                rely_frame_plots = rely_frame_exprs
                self.est_log_cb_salvos = copy.deepcopy(self.est_log_cb)            
                self.frame_exprs.place_forget()

            else: #Se self.inds_setas = [1, >0]

                frame_masters.insert(0, self.frame_exprs)
                rely_frame_plots = rely_frame_exprs + self.arel_frame_exprs + self.mrel_frames_dados

                self.frame_exprs.config(height = (self.arel_frame_exprs)*self.alt_jan_pxls)
                self.frame_exprs.place(relx = self.xrel_frame, rely = rely_frame_exprs)

            self.frame_plots.config(height = (1 - rely_frame_plots - self.yrel_frame)*self.alt_jan_pxls)
            self.frame_plots.place(relx = self.xrel_frame, rely = rely_frame_plots, anchor='nw')

        else: #Se self.inds_setas = [0, 0]
            
            frame_masters = [self.frame_exprs]

            self.frame_exprs.config(height = (1 - rely_frame_exprs - self.yrel_frame)*self.alt_jan_pxls)
            self.frame_exprs.place(relx = self.xrel_frame, rely = rely_frame_exprs)
            
            self.frame_plots.place_forget()
            self.campo_cb.place_forget()
        
        if self.exib_leg: 
            
            for widget in self.frame_leg.winfo_children(): widget.destroy()
            self.frame_leg.config(height=0)
            self.frame_leg.place_forget()

            self.DelayAnimac(frame_masters, 0, [])

        threading.Thread(target = lambda: self.GerarDados(), daemon=True).start()

    def DelayAnimac(self, frame_masters, num_pontos, lista_lars_lbl): #ESSE MÉTODO CRIA UMA ANIMAÇÃO DE DELAY ENQUANTO OS DADOS ESTÃO SENDO GERADOS

        for i, frame in enumerate(frame_masters):
            
            for widget in frame.winfo_children(): 
                
                if type(widget)!=Label: widget.destroy()

            msg_delay = self.msg_delay[self.inds_setas[0]][0 if self.inds_setas[0] else self.inds_setas[1]][i] + num_pontos*'.'
            self.labels_delay[i].config(text=msg_delay)

            if num_pontos==0: lista_lars_lbl.insert(0, self.labels_delay[i].winfo_reqwidth())

            self.labels_delay[i].place(x = (frame.cget('width') - lista_lars_lbl[-1-i])/2 - frame.cget('bd') - frame.cget('highlightthickness'), rely = 0.5, anchor='w')

        num_pontos = (num_pontos + 1)%4

        self.id_animac = self.janela.after(500, lambda: self.DelayAnimac(frame_masters, num_pontos, lista_lars_lbl))

    def GerarDados(self): #ESSE MÉTODO ACESSA O MATPLOTLIB PARA GERAR OS GRÁFICOS, EXPRESSÕES E DIAGRAMAS

        figs_salvas = self.figs_salvas[self.inds_setas[0]][self.inds_setas[1]] #Acessando figuras salvas através dos índices das setas
        self.lim_scroll = [] #(Re)inicializando variável limites do eixos do evento scroll
        self.args_eixos = {} #Inicializando dicionário contendo argumentos dos eixos
        self.ponto_graf = {} #(Re)nicializando variável self.ponto_graf como None

        if self.inds_setas==[0, 0]: #se os índices das setas forem zero, uma expressão é gerada 
            
            key = 0 #A chave de acesso em figs_salvas é zero
            dados_gerados = {self.frame_exprs: figs_salvas[key][0] if key in figs_salvas else [
                                                                                                    ((self.resultado.FigsExprs(self.inds_setas[0])[0], True), #Argumentos da figura
                                                                                                     #Argumentos do canvas
                                                                                                     ([Canvas, 0, 0], [0, 0, self.frame_exprs.cget('width'), self.frame_exprs.cget('height'), 'nw']),
                                                                                                     #Eventos
                                                                                                     {"<Enter>": lambda event, 
                                                                                                                        args_fig_ttip=[0.5, 0.1, 's', 'n'], 
                                                                                                                        fig_ttip=self.resultado.FigToolTip([self.inds_setas[0], self.frame_exprs.id[1]]): 
                                                                                                                        self.ExibirToolTip((event, Widget), args_fig_ttip, fig_ttip=fig_ttip),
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
                                                            ((dados_fig[0][0], i==(len(figs_leg)-1 if self.ind_leg==-1 or self.ind_leg>=len(figs_leg) else self.ind_leg)),)
                                                            + dados_fig[1:]
                                                            for i, dados_fig in enumerate(dados_figs_expr)
                                                        ],
                                        self.frame_plots: [ 
                                                            ((dados_figs_graf[0][0][0], self.exib_leg),)
                                                            + dados_figs_graf[0][1:]
                                                        ],
                                        self.frame_leg: [
                                                            ((dados_fig[0][0], self.exib_leg),)
                                                            + dados_fig[1:] for dados_fig in dados_figs_leg
                                                        ]
                                    }

                else: #Se val_bool for False, os dados são gerados

                    fig_graf = self.resultado.FigGraf(self.inds_setas[1], self.est_log_cb_salvos) #Gerando figura dos gráficos
                    figs_exp = self.resultado.FigsExprs(self.inds_setas[0]) #Gerando figuras das expressões
                    figs_leg = self.resultado.FigsLeg() #Gerando figuras das legendas

                    dados_gerados = {
                                        self.frame_exprs: [
                                                                ((fig_expr, i==len(figs_exp)-1), #Argumentos da figura
                                                                 ([Canvas, 0, i], [0, 0, self.frame_exprs.cget('width'), self.frame_exprs.cget('height'), 'nw']), #Argumentos do canvas
                                                                 #Eventos
                                                                 {"<Enter>": lambda event,
                                                                                    args_fig_ttip = [0, 0, 's', 'n'],
                                                                                    fig_ttip = self.resultado.FigToolTip([self.inds_setas[0], self.frame_exprs.id[1]]):
                                                                                    self.ExibirToolTip((event, Widget), args_fig_ttip, fig_ttip=fig_ttip),
                                                                  "<Leave>": self.ApagarToolTip})
                                                                 
                                                                for i, fig_expr in enumerate(figs_exp)
                                                            ],
                                        self.frame_plots: [
                                                                ((fig_graf, True), #Argumentos da figura
                                                                 ([Canvas, 1, 0], [0, 0, self.frame_plots.cget('width'), self.frame_plots.cget('height'), 'nw']), #Argumentos do canvas
                                                                 #Eventos
                                                                 {("motion_notify_event", 
                                                                   "scroll_event", 
                                                                   "button_press_event", 
                                                                   "button_release_event")[i]: lambda event,
                                                                                                      fig = fig_graf,
                                                                                                      args_fig_ttip = ([self.inds_setas[0], self.frame_plots.id[1], 1], [0, 0.02, 'center', 'n']):
                                                                                                      self.EventoMPL(event, fig, args_fig_ttip) for i in range(4)})
                                                            ],
                                        self.frame_leg: [
                                                                ((fig, True), #Argumentos da figura
                                                                 #Argumentos do canvas
                                                                 ([Canvas, 2, i], [0, 
                                                                                   i*(fig.get_figheight()*fig.dpi + self.mrel_boxes_leg*self.lar_jan_pxls), 
                                                                                   fig.get_figwidth()*fig.dpi, 
                                                                                   fig.get_figheight()*fig.dpi,
                                                                                   'nw']),
                                                                 #Eventos
                                                                 {"<Enter>": lambda event,
                                                                                    args_fig_ttip = [0, 0, 's', 'nw'],
                                                                                    fig_ttip = self.resultado.FigToolTip([self.inds_setas[0], self.frame_leg.id[1], 0, i]):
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

                if self.exib_leg and len(figs_leg)>1: #se self.exib_leg for True e o número de figuras da legenda for maior que 1
                    
                    eixos_graf = fig_graf.get_axes()[0] #Objeto axes da figura do gráfico
                    x_min, x_max = eixos_graf.get_xlim() #Extraindo limites do eixo x
                    y_min, y_max = eixos_graf.get_ylim() #Extraindo limites do eixo y
                    [x_min_px, y_min_px], [x_max_px, y_max_px] = eixos_graf.transData.transform([[x_min, y_min], [x_max, y_max]]) #Convertendo os limites dos eixos em pixels
                    lar_fig_graf, alt_fig_graf = fig_graf.get_figwidth()*fig_graf.dpi, fig_graf.get_figheight()*fig_graf.dpi #Calculando largura e altura da figura
                    lar_bd_frame_plot = self.frame_plots.cget('bd') + self.frame_plots.cget('highlightthickness') #Largura da borda do frame do gráfico
                    x_leg = self.frame_plots.winfo_x() + lar_bd_frame_plot + (x_min_px + self.mrel_leg_x*(x_max_px - x_min_px))*(self.frame_plots.cget('width') - 2*lar_bd_frame_plot)/lar_fig_graf #Calculando coordenada x do frame da legenda
                    y_leg = self.frame_plots.winfo_y() + lar_bd_frame_plot + (alt_fig_graf - y_min_px - self.mrel_leg_y*(y_max_px - y_min_px))*(self.frame_plots.cget('height') - 2*lar_bd_frame_plot)/alt_fig_graf #Calculando coordenada y do frame da legenda
                    lar_bd_frame_leg = self.frame_leg.cget('bd') + self.frame_leg.cget('highlightthickness') #Largura da borda do frame da legenda
                    self.frame_leg.config(width = figs_leg[0].get_figwidth()*figs_leg[0].dpi + 2*lar_bd_frame_leg, 
                                          height = len(figs_leg)*figs_leg[0].get_figheight()*figs_leg[0].dpi + (len(figs_leg)-1)*self.mrel_boxes_leg*self.lar_jan_pxls + 2*lar_bd_frame_leg) #Alterando argumentos do frame da legenda
                    self.frame_leg.place(x=x_leg, y=y_leg, anchor=self.anc_frame_leg) #Posicionando frame da legenda
                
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
                                                                                            args_fig_ttip = (self.inds_setas, [0, 0.02, 's', 'n']):
                                                                                            self.EventoMPL(event, fig, args_fig_ttip)})
                                                        ]
                                    }
            
            self.campo_cb.place(relx = self.xrel_cboxs_user if self.interface=='USUARIO' else self.xrel_cboxs_test, 
                                rely = 0, 
                                anchor='nw') #Posicionando o canvas checkbox na janela

        self.janela.after(0, lambda: self.ExibirDados(dados_gerados, key))

    def ExibirDados(self, dados, key): #ESSE MÉTODO FAZ CONEXÃO ENTRE O TKINTER E O MATPLOTLIB PARA EXIBIR OS DADOS NA TELA

        if self.id_animac: self.janela.after_cancel(self.id_animac)

        for (master, figs_dados) in dados.items():

            for args_fig in figs_dados:

                args_fig, args_canvas, eventos = args_fig #Argumentos da figura, argumentos do canvas e eventos

                if args_fig[1]:

                    x_cfig, y_cfig, lar_cfig, alt_cfig, anc = args_canvas[1] #argumentos do canvas
                    canvas_dados = FigureCanvasTkAgg(args_fig[0], master=master) #canvas dados
                    canvas_fig = canvas_dados.get_tk_widget() #canvas da figura
                    canvas_fig.config(**self.canvas_args, width=lar_cfig, height=alt_cfig) #Atualizando canvas
                    canvas_fig.place(x=x_cfig, y=y_cfig, anchor=anc)  #Posicionando canvas no frame       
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
                                [Rational(el.get()) if self.ValBoolNum(el.get()) else el.get() for el in canvas.winfo_children() if type(el)==Entry][0] 
                                for canvas in self.campo_input.winfo_children() if canvas.id[0][0]==Entry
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
                    self.exib_leg = True #(Re)inicializando variável exibir legenda
                    self.resultado = Resultados(self.dados_spin, self.dados_inter) #Criando instância da classe Resultados
                    self.label_J, self.label_inters = self.resultado.bools_J, self.resultado.conj_inters #(Re)inicializando variáveis self.label_J e self.label_inters
                    self.labels_cb = list((self.label_inters | self.label_J).values())[:0:-1] #Lista de títulos para os checkboxes
                    self.lbls_cb_abrev = tuple(label[0][0] for label in self.labels_cb) #Lista de títulos abreviados para os checkboxes
                    self.txt_tool_tip[Canvas]['oval'] = [((f"{label[0][1]}", f"Marcar {label[0][0]}"), (f"{label[0][1]}", f"Desmarcar {label[0][0]}")) for label in self.labels_cb] #Adicionando títulos dos checkboxes à lista de tooltips
                    self.est_log_cb = [[False, True], (len(self.label_inters)-1)*[False] + [True]] #(Re)inicializando varíavel "global" self.self.est_log_cb
                    self.est_log_cb_salvos = copy.deepcopy(self.est_log_cb) #O estado lógico dos checkboxes é guardado sempre que a função Calcular é chamada
                    self.figs_salvas = [[{}, {}], len(self.tits_setas[1][1])*[{}]]
                    self.tool_tip, self.id_delay = None, None #Inicializando variáveis self.tool_tip e self.id_delay
                    self.dados_but = [] #(Re)inicializando lista de parâmetros do gráfico do evento "button_press_event"
                    if self.campo_cb: self.campo_cb.destroy()
                    self.ElementosDados() #Criando elementos dependentes
                    self.AtualizarWidgets() #Atualizando widgets

                else:

                    str_dados = [self.tits_input[i][:-2].lower() for i in range(len(condicoes)) if not condicoes[i]]
                    erros.append(f'Condições não satisfeitas para {' e '.join([', '.join(str_dados[:-1]), str_dados[-1]])}!')
                    raise ValueError('\n\n'.join(erros))
         
        except ValueError as ve: messagebox.showerror("Erros:", f"{ve}")

    def Plotar(self): 
        
        self.est_log_cb_salvos = copy.deepcopy(self.est_log_cb) #O estado lógico dos checkboxes é guardado sempre que a função Plotar é chamada
        self.exib_leg = True #Exibir e ativar a legenda sempre que a função Plotar é chamada
        self.AtualizarWidgets() #Atualizando interface
