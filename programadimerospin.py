#DETERMINAÇÃO DO COMPORTAMENTO MAGNÉTICO DE UM SISTEMA DE DÍMEROS DESACOPLADOS DE SPINS SUJEITOS À INTERAÇÃO DE TROCA + INTERAÇÃO DIPOLAR

#importando funções e bibliotecas

from sympy.physics.matrices import Matrix
from sympy.physics.quantum import TensorProduct
from sympy.physics.quantum.cg import CG
from sympy import *
from matplotlib import rcParams
import matplotlib.pyplot as plt
import sympy as smp
import numpy as np
import matplotlib.ticker as ticker
import matplotlib.gridspec as gridspec

spin1 = smp.Rational(input("spin 1: "))
spin2 = smp.Rational(input("spín 2: "))
#num = int(input("Entre com um número de dímeros para o sistema: "))
add_campo = str(input("Adicionar campo magnético? "))
add_dipolar_axial = str(input("Adicionar interação dipolar? "))

#Definindo parâmetros

dim1 = int(2*spin1+1) #dimensão do espaço de estados do spin 1
dim2 = int(2*spin2+1) #dimensão do espaço de estados do spin 2
ℏ = 1  #Constante reduzida de Planck

#Criando símbolos

J = Symbol('J', real=True, constant=True,  positive=True)  #Constante de acoplamento magnético
N = Symbol('N', real=True, constant=True,  positive=True)  #Número de dímeros
k = Symbol('k', real=True, constant=True,  positive=True)  #Constante de Boltzmann
g = Symbol('g', real=True, constant=True,  positive=True)  #Constante giromagnética
μz = Symbol('μz', real=True, constant=True, positive=True)  #Momento magnético na direção z
μB = Symbol('μB', real=True, constant=True, positive=True)  #Magneton de Bohr
μ0 = Symbol('μ0', real=True, constant=True, positive=True)  #Permeabilidade magnética do vácuo
β = Symbol('β', real=True, constant=False, positive=True)  #Fator beta
x = Symbol('x', real=True, constant=False, positive=True)  #Variável de substituição
y = Symbol('y', real=True, constant=True, positive=False)  #Variável de substituição
T = Symbol('T', real=True, constant=False, positive=True)  #Variável de substituição
Bz = Symbol('Bz', real=True, constant=True, positive=True)  #Campo magnético na direção z
bz = Symbol('bz', real=True, constant=False, positive=True)  #bz = g*μB*Bz
D = Symbol('D', real=True, constant=True, positive=True)

#Escopo do programa

def PRODUTO_INTERNO(spin_estado1,spin_estado2,m1,m2): #ESSA FUNÇÃO CALCULA O PRODUTO INTERNO ENTRE DOIS ESTADOS NA BASE LOCAL OU ACOPLADA (BRA-KET)
    
    if spin_estado1==spin_estado2 and m1==m2: return 1  #se os estados forem iguais, o produto interno é 1
    else: return 0 #se forem diferentes, o produto interno é 0

def PRODUTO_TENSORIAL(entidade, operador): #ESSA FUNÇÃO EXPANDE A MATRIZ DE UM OPERADOR ATRAVÉS DA OPERAÇÃO PRODUTO TENSORIAL

    if entidade == 1: OpExpand = TensorProduct(operador,eye(dim2))
    if entidade == 2: OpExpand = TensorProduct(eye(dim1),operador)

    return OpExpand

def CONSTRUTOR_OPERADOR(base, spin, operador): #ESSA FUNÇÃO CONSTRÓI UM OPERADOR DE SPIN NA BASE LOCAL OU ACOPLADA

    Op = Matrix([]) #inicializando o operador Op como uma matriz vazia

    m1 = spin #inicializando m1 
    s1 = spin #inicializando s1
    count = 0 #inicializando contador de linhas
        
    while m1>=-s1: #esse laço gera as linhas da matriz do operador

        linha_nova = [] #toda vez que uma linha é adicionada, a lista é inicializada
        matriz_linha = 0 #toda vez que uma linha é adicionada, a matriz linha é inicializada
        m2 = spin #(re)inicializando m2
        s2 = spin #(re)inicializando s2

        while m2>=-s2: #esse laço gera as colunas da matriz do operador

            #um novo elemento é gerado a cada valor de m2
                
            if operador == 'componente_z': elemento_matriz = m2*ℏ*PRODUTO_INTERNO(s1,s2,m1,m2)
            if operador == 'escada+': elemento_matriz = sqrt(spin*(spin + 1) - m2*(m2 + 1))*ℏ*PRODUTO_INTERNO(s1,s2,m1,m2+1)
            if operador == 'escada-': elemento_matriz = sqrt(spin*(spin + 1) - m2*(m2 - 1))*ℏ*PRODUTO_INTERNO(s1,s2,m1,m2-1)

            linha_nova.append(elemento_matriz) #nova linha gerada

            m2 = m2-1 #m2 varre o intervalo de -s2 a +s2

            if base=='acoplada' and m2<-s2: #na base acoplada, quando m2 atinge o valor extremo do spin

                s2 = s2-1 #o spin é diminuido em 1 unidade
                m2 = s2 #e m2 retorna ao maior valor

        m1 = m1-1 #m1 varre o intervalo de -s1 a +s1
        
        if base=='acoplada' and m1<-s1: #na base acoplada, quando m2 atinge o valor extremo do spin

            s1 = s1-1 #o spin é diminuido em 1 unidade
            m1 = s1 #e m2 retorna ao maior valor
                
        matriz_linha = Matrix([linha_nova]) #a linha é convertida numa matriz para entrar na funcao row_insert
        Op = Op.row_insert(count, matriz_linha) #linha inserida na matriz Op
        count = count+1 #conta o número de linhas da matriz Op
        
    return Op

def MATRIZ_TRANSFORM(spin1,spin2): #ESSA FUNÇÃO CONSTRÓI A MATRIZ MUDANÇA DE BASE (OU MATRIZ DE TRANSFORMAÇÃO)

    min_spin_total = ((spin1 - spin2)*(spin1 - spin2))**(1/2) #Valor minimo do spin total
    max_spin_total = spin1 + spin2 #Valor maximo do spin total

    matriz_transf = [] #inicializando a matriz mudança de base (ou de transformaçao)

    for spin_total in np.arange(max_spin_total, min_spin_total-1,-1):
        for comp_spin_total in np.arange(spin_total, -spin_total-1, -1):

            linha_matrix_transf = [] #Toda vez que uma linha da matriz mudança de base e gerada, a linha seguinte começa a ser gerada
            
            for comp_z_spin1 in np.arange(spin1, -spin1-1,-1):
                for comp_z_spin2 in np.arange(spin2, -spin2-1, -1):
            
                    coef_clebsch_gordan = CG(j1=spin1, m1=comp_z_spin1, j2=spin2, m2=comp_z_spin2, j3=spin_total, m3=comp_spin_total).doit() #coeficiente de Clebsch-Gordan
                    linha_matrix_transf.append(coef_clebsch_gordan) #adicionando o coeficiente de Clebsch-Gordan como elemento da matriz mudança de base

            matriz_transf.append(linha_matrix_transf) #Adicionando linha a matriz mudança de base

    matriz_transf = Matrix(matriz_transf)
    
    return matriz_transf

def MATRIZ_BASE_ACOPLADA(matriz_base_local): #ESSA FUNÇÃO TRANSFORMA UM OPERADOR DA BASE LOCAL PARA A BASE ACOPLADA

    matriz_transf = MATRIZ_TRANSFORM(spin1,spin2)
    transp_matriz_transf = MATRIZ_TRANSFORM(spin1,spin2).transpose()

    matriz_base_acoplada = matriz_transf*matriz_base_local*transp_matriz_transf

    return matriz_base_acoplada

def HAMILTONIANO(spin1,spin2): #ESSA FUNÇÃO CALCULA O HAMILTONIANO DO SISTEMA NA BASE ACOPLADA

    #Calculando a componente z e os operadores escada de ambos os spins
    
    S1z = PRODUTO_TENSORIAL(1,CONSTRUTOR_OPERADOR('local', spin1, 'componente_z')) #componente z do vetor-operador S1 do spin 1
    S2z = PRODUTO_TENSORIAL(2,CONSTRUTOR_OPERADOR('local', spin2, 'componente_z')) #componente z do vetor-operador S2 do spin 2

    S1p = PRODUTO_TENSORIAL(1,CONSTRUTOR_OPERADOR('local', spin1, 'escada+')) #operador de levantamento do spin 1
    S1n = PRODUTO_TENSORIAL(1,CONSTRUTOR_OPERADOR('local', spin1, 'escada-')) #operador de abaixamento do spin 1

    S2p = PRODUTO_TENSORIAL(2,CONSTRUTOR_OPERADOR('local', spin2, 'escada+')) #operador de levantamento do spin 2
    S2n = PRODUTO_TENSORIAL(2,CONSTRUTOR_OPERADOR('local', spin2, 'escada-')) #operador de abaixamento do spin 2

    Sz = CONSTRUTOR_OPERADOR('acoplada', spin1 + spin2, 'componente_z') #componente z do conjunto de spins na base acoplada

    #Combinando operadores

    prod_comp_z = S1z*S2z #produto das componentes z

    comb_ops_desenv = Rational(1/2)*(S1p*S2n + S1n*S2p) + prod_comp_z #desenvolvimento do produto S1*S2

    #Fazendo a transformaçao operadores para a base acoplada

    comb_ops_ba = MATRIZ_BASE_ACOPLADA(comb_ops_desenv) #Diagonalizando a matriz ProdOpsDesenv

    prod_comp_z_ba = MATRIZ_BASE_ACOPLADA(prod_comp_z) #Diagonalizando o produto das componentes z

    #Interações a serem adicionadas (opcionalmente) ao hamiltoniano de troca
    
    if add_campo == 'sim': termo_campo = bz*Sz
    if add_campo == 'nao': termo_campo = zeros(dim1*dim2,dim1*dim2)

    if add_dipolar_axial == 'sim': termo_dipolar = D*(prod_comp_z_ba - smp.Rational(1,3)*comb_ops_ba)
    if add_dipolar_axial == 'nao': termo_dipolar = zeros(dim1*dim2,dim1*dim2)

    #Hamiltoniano de Heisenberg na base acoplada:

    Hh_ba = -J*comb_ops_ba

    #Temos o hamiltoniano total com os termos de interação somados ao hamiltoniano de Heinsenberg:

    H_total = Hh_ba + termo_campo + termo_dipolar

    return H_total

def FUNCAO_DE_PARTICAO(): #ESSA FUNÇÃO CALCULA A FUNÇÃO DE PARTIÇÃO DO SISTEMA A PARTIR DO HAMILTONIANO

    Hd_mod = exp((-1/k*T)*HAMILTONIANO(spin1,spin2)) #Calculando a exponencial da matriz (-1/k*T)*HAMILTONIANO()
    Z = Hd_mod.trace() #Calculando o traço da matriz exponencial

    return Z

def FUNCAO_DENSIDADE(funcao): #ESSA FUNÇÃO CALCULA AS FUNÇÕES DENSIDADES TERMODINÂMICAS DO SISTEMA A PARTIR DA FUNÇÃO DE PARTIÇÃO
    
    if funcao == 'energia_interna_reduzida':

        u = -(k*T**2)*diff(ln(FUNCAO_DE_PARTICAO()),T)
        return u
    
    if funcao == 'entropia_reduzida':

        s = -β*(k*T**2)*diff(ln(FUNCAO_DE_PARTICAO()),T) + ln(FUNCAO_DE_PARTICAO())
        return s
    
    if funcao == 'energialivrehelmholtz':

        t = -k*T*ln(FUNCAO_DE_PARTICAO())
        return t
    
    if funcao == 'calorespecifico':

        c = (1/(k*T**2))*diff(ln(FUNCAO_DE_PARTICAO()),T,2)
        return c

def LIMITE_PROPRIEDADES(funcao, valor_limite): #ESSA FUNÇÃO CALCULA O LIMITE DE UMA FUNÇÃO DENSIDADE PARA

    limite = limit(funcao,T,valor_limite)

    return limite

#def PLOTGRAFICO(funcao):

"""def LATEX_PARA_PNG(string_latex): #ESSA FUNÇÃO GERA UMA IMAGEM PNG A PARTIR DE UM COMANDO LATEX

    fig = plt.figure()

    plt.axis("off")
    plt.text(0.5,0.5, f"${latex_str}$", size=50, ha="center", va="center")

    pdf_path = "result.pdf"
    png_path = "result.png"

    plt.savefig(pdf_path, format="pdf",bbox_inches="tight",pad_inches=0.4)
    plt.close(fig)

    images = convert_from_path(pdf_path)
    images[0].save(png_path, "PNG")

    return png_path"""

def GERADOR_LATEX(): #ESSA FUNÇÃO GERA UM COMANDO LATEX A PARTIR DE UM TEXTO

    H_total = HAMILTONIANO(spin1,spin2) #Hamiltoniano total

    string_matriz = "" #inicializando a string da matriz do hamiltoniano

    for elemento in range(0, dim1**2*dim2**2):

        string_numerador = "" #toda vez que um elemento da matriz do hamiltoniano é formatado numa string, a string numerador é inicializada
        string_denominador = "" #toda vez que um elemento da matriz do hamiltoniano é formatado numa string, a string denominador é inicializada

        string_elemento = str(H_total[elemento]) #formatando cada elemento da matriz do hamiltoniano numa string

        if "/" in string_elemento: #se o símbolo de divisão "/" existir na string do elemento, é criada uma string para o numerador e outra para o denominador da fração
            
            for char in range(0,len(string_elemento)):

                if char<string_elemento.index("/") and string_elemento[char]!="*": string_numerador = string_numerador + string_elemento[char]
                if char>string_elemento.index("/") and string_elemento[char]!="*": string_denominador = string_denominador + string_elemento[char]

            string_matriz = string_matriz + r"\frac{" + string_numerador + "}{" + string_denominador + "}" #adicionando a string elemento na string da matriz

        else: #caso não houver o símbolo de divisão "/" na string , apenas a string do numerador é criada e adicionada à string da matriz

            for char in range(0,len(string_elemento)):

                if string_elemento[char]!="*": string_numerador = string_numerador + string_elemento[char]
                
            string_matriz = string_matriz + string_numerador #adicionando a string elemento na string da matriz

        if elemento < dim1**2*dim2**2 - 1 and (elemento+1)%(dim1*dim2)!=0: string_matriz = string_matriz + " & "
        if elemento < dim1**2*dim2**2 - dim1*dim2 and (elemento+1)%(dim1*dim2)==0: string_matriz = string_matriz + r" \\ "
                
    string_latex = r"$\left(\begin{array}{cccccccccccccccccccc} " + string_matriz + r" \end{array}\right)$" #comando LaTeX

    return string_latex

def IMPRIMIR_SAIDA():

    rcParams['text.usetex'] = True

    plt.text(0, 1, GERADOR_LATEX(), fontsize=14)
    ax = plt.gca()
    ax.axes.get_xaxis().set_visible(False)
    ax.axes.get_yaxis().set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.spines['left'].set_visible(False)

    plt.show()

    print(GERADOR_LATEX())

    #HAMILTONIANO
    
    print("\nRepresentação do hamiltoniano de Heisenberg na base acoplada:\n")
    pprint(HAMILTONIANO(spin1,spin2))

    """#FUNÇÃO DE PARTIÇÃO
    
    print("\nFunção de partição: \n\nZn =",FUNCAO_DE_PARTICAO(),"\n")
    print("\n")

    #ENERGIA INTERNA REDUZIDA

    u = FUNCAO_DENSIDADE('energia_interna_reduzida')
    
    print("Energia interna reduzida:\n")
    print("u =",u)
    print("\n")
    print("J > 0 (ferromagnético):\n")
    print("T → 0: u →",LIMITE_PROPRIEDADES(u, 0))
    print("T → ∞: u →",LIMITE_PROPRIEDADES(u, oo))
    print("\n")

    #ENTROPIA REDUZIDA

    s = FUNCAO_DENSIDADE('entropia_reduzida')
    
    print("Entropia reduzida:\n")
    print("s =",s)
    print("\n")
    
    print("T → 0: u →",LIMITE_PROPRIEDADES(s, 0))
    print("T → ∞: u →",LIMITE_PROPRIEDADES(s, oo))
    print("\n")

    #ENERGIA LIVRE DE HELMHOLTZ REDUZIDA

    f = FUNCAO_DENSIDADE('energia_livre_helmholtz')
    
    print("Energia livre de Helmholtz reduzida:\n")
    print("f =",f)
    print("\n")

    print("T → 0: u →",LIMITE_PROPRIEDADES(f, 0))
    print("T → ∞: u →",LIMITE_PROPRIEDADES(f, oo))
    print("\n")

    #CALOR ESPECÍFICO

    c = FUNCAO_DENSIDADE('calor_especifico')
    
    print("Calor específico:\n")
    print("c =",c)
    print("\n")

    print("T → 0: u →",LIMITE_PROPRIEDADES(c, 0))
    print("T → ∞: u →",LIMITE_PROPRIEDADES(c, oo))
    print("\n")"""

IMPRIMIR_SAIDA()

"""

#Plotando gráfico das quantidades magnéticas e termodinâmicas do sistema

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

def imprimirsaida():

    print("Representação do hamiltoniano de Heisenberg na base acoplada:\n")
    pprint(hamiltoniano())

"""
