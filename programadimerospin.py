import tkinter as tk

def toggle_selection(event):
    x, y = event.x, event.y
    for i, (x0, y0, x1, y1) in enumerate(checkboxes_coords):
        if x0 <= x <= x1 and y0 <= y <= y1:
            selected_options[i] = not selected_options[i]
            update_checkboxes()

def update_checkboxes():
    canvas.delete("all")
    for i, (selected, (x0, y0, x1, y1)) in enumerate(zip(selected_options, checkboxes_coords)):
        canvas.create_oval(x0, y0, x1, y1, outline="black", width=2, fill="green" if selected else "white")
        if selected:
            center_x = (x0 + x1) / 2
            center_y = (y0 + y1) / 2
            canvas.create_oval(center_x - 5, center_y - 5, center_x + 5, center_y + 5, outline="black", width=0, fill="black")

def show_selection():
    print("Opções selecionadas:", selected_options)

root = tk.Tk()
root.title("Caixas de Marcação")

selected_options = [False, False, False]

canvas = tk.Canvas(root, width=100, height=150)
canvas.grid(row=0, column=0, columnspan=2)

checkboxes_coords = [(10, 20 + i * 30, 30, 40 + i * 30) for i in range(3)]

canvas.bind("<Button-1>", toggle_selection)

show_button = tk.Button(root, text="Mostrar Seleção", command=show_selection)
show_button.grid(row=1, column=0, columnspan=2, pady=10)

update_checkboxes()

root.mainloop()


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
