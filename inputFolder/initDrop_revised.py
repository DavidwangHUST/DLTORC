import numpy as np
from numpy import power
from scipy.optimize import fsolve
import cantera as ct
import matplotlib.pyplot as plt
import pdb

plt.rcParams.update({
    "font.family": "sans-serif",
    # "font.serif": ["Computer Modern Roman"],
    # "text.usetex": True,
    # "pgf.texsystem": "pdflatex",
    # "pgf.preamble": [
    #     r"\usepackage{amsmath}",
    #     r"\usepackage{amssymb}",
    # ],
    "font.size": 18,
})  

def latent_heat_heptane(T):
    """
    Compute the latent heat of vaporization of liquid n-heptane at temperature T.
    
    Parameters
    ----------
    T : float or array-like
        Temperature in Kelvin. Should be <= critical temperature (540.2 K).
    
    Returns
    -------
    L : float or ndarray
        Latent heat of vaporization in J/kg.
    
    Notes
    -----
    Uses the empirical form:
        L(T) = L0 * exp(-beta * Tr) * (1 - Tr)^beta
    where
        Tr = T / Tc
        Tc   = 540.2 K      (critical temperature)
        beta = 0.2831       (fitting exponent)
        L0   = 3.635e6 J/kg (prefactor = 363.53 kJ/mol ÷ 0.10020 kg/mol)
    """
    T = np.asarray(T, dtype=float)
    Tc = 540.2
    beta = 0.2831
    L0 = 363.53e3 / 0.10020  # (J/mol) ÷ (kg/mol) = J/kg
    
    Tr = T / Tc
    # enforce Tr <= 1
    Tr = np.minimum(Tr, 1.0)
    
    return L0 * np.exp(-beta * Tr) * (1.0 - Tr)**beta

def waterVaporPressure(T) :
    # return 1e5*np.power(10,4.6543 - (1435.264/(T - 64.84))) # returns Pa, where T is in K
    return  1.0e5*pow(10,4.02832-(1268.636/(T-56.199))) # heptane vapor equation, units: Pa, where T is in K
    #return 1e3*np.exp(16.7 - (4060.0/(T - 37.0))) # returns Pa, where T is in K

def genLiquidMassFracArr(gas,dropTemp:float,P:float,dropSpec:str) :
    X =  "{0}:{1:.5e}".format(dropSpec,1.0)
    gas.TPX = dropTemp,P,X
    massArr_ = gas.Y
    # print(gas.Y)
    return massArr_

def setGas(gas,T,P,Y_,YII_) :
    YgasNN = gas.n_species
    Ygas_ = np.zeros(YgasNN)
    Ygas_[YII_] = Y_
    gas.TPY = T, P, Ygas_
    return gas

def solveTempProfile(Td,Tinf,Mdot,heatVap,gas,YcII,YcCoeff,Rd,Wmix) :
    # Properties for computing gradient of temperature at Rd
    Yc = specProfile(YcCoeff,Rd,Rd+Wmix)
    rho = gas.density
    Dc = gas.mix_diff_coeffs_mass[YcII]
    dYc = 3*YcCoeff[0]*Rd*Rd + 2*YcCoeff[1]*Rd + YcCoeff[2]
    thermCond = gas.thermal_conductivity #units: W/m/K

    # Compute gradient at Rd
    # dTdr_Rd = (Mdot * Yc - rho * Dc * dYc) * heatVap / thermCond
    dTdr_Rd = Mdot * heatVap / (thermCond * Rd * Rd) #units: K/m
    
    # Set up matrices 4th degree polynomial defining temperature profile
    A_T = np.array([[ power(Rd,3),        power(Rd,2),      Rd,      1], \
                    [ power(Rd+Wmix,3),   power(Rd+Wmix,2), Rd+Wmix, 1], \
                    [ 3*power(Rd,2),      2*Rd,             1,       0], \
                    [ 3*power(Rd+Wmix,2), 2*(Rd+Wmix),      1,       0]])

    B_T = np.array([Td, Tinf, dTdr_Rd, 0])
    
    # Solve for constants of polynomial
    Tcoeff = np.linalg.solve(A_T,B_T)

    return Tcoeff

def genMdot(gas,Yc_coeff,YcII,Rd,Wmix):
    Dc = gas.mix_diff_coeffs_mass[YcII] #units: m^2/s
    rho = gas.density #units: kg/m^3
    Yc = specProfile(Yc_coeff,Rd,Rd+Wmix)
    Mdot = - rho * Dc * Rd * Rd / (1 - Yc) * (3*Yc_coeff[0]*Rd*Rd + 2*Yc_coeff[1]*Rd + Yc_coeff[2]) #units: kg/s
    return Mdot

def specProfile(Ycoeff,x_,RdWmix) :
    x_ = np.array(x_)
    x_[x_ >= RdWmix] = RdWmix
    return Ycoeff[0]*x_*x_*x_ + Ycoeff[1]*x_*x_ + Ycoeff[2]*x_ + Ycoeff[3]
    
def genSpecInfo(dYcdr,Yp_,YpII_,Wmix,mech,T,P,Rd,Td,YcII,YbII,Yc_inf,Yinf_):
    gas = ct.Solution(mech) 
    
    YpNN = len(Yp_)
    
    MWc = gas.molecular_weights[YcII]
    MWp_ = gas.molecular_weights[YpII_]
    
    Ycoeff = np.zeros([YpNN+1,4])
    
    Kterm = waterVaporPressure(Td) * MWc / P
    #Wf = 1.0 / (1.0 + (Kterm * np.sum(Yp_ / MWp_) / (1 - Kterm / MWc)))
    Wf = 1.0 / (np.sum(Yp_) + (Kterm * np.sum(Yp_ / MWp_) / (1 - Kterm / MWc)))
    
    Y_ = np.concatenate((   Yp_*Wf   ,   [Kterm*Wf*np.sum(Yp_/MWp_)/(1-Kterm/MWc)]    ))
    YII_ = np.concatenate((YpII_,[YcII]))
    
    Ac = np.array([[Rd*Rd*Rd,                      Rd*Rd,               Rd,      1],\
                   [(Rd+Wmix)*(Rd+Wmix)*(Rd+Wmix), (Rd+Wmix)*(Rd+Wmix), Rd+Wmix, 1],\
                   [3*(Rd+Wmix)*(Rd+Wmix),         2*(Rd+Wmix),         1,       0],\
                   [3*Rd*Rd,                       2*Rd,                1,       0]])
    Bc = np.array([Y_[-1],\
                   Yc_inf,\
                   0,\
                   dYcdr])
    Ycoeff[-1,:] = np.linalg.solve(Ac,Bc)
    
    gas = setGas(gas,T,P,Y_,YII_)
    Dc = gas.mix_diff_coeffs_mass[YcII]
    rho = gas.density
    Mdot = genMdot(gas,Ycoeff[-1,:],YcII,Rd,Wmix)
    
    for YJJ in np.arange(YpNN) :    
        YII = YII_[YJJ]
        if YII != YbII :
            DJJ = gas.mix_diff_coeffs_mass[YII]
            AJJ = np.array([[3*Rd*Rd,                       2*Rd,                1,       0],\
                            [(Rd+Wmix)*(Rd+Wmix)*(Rd+Wmix), (Rd+Wmix)*(Rd+Wmix), Rd+Wmix, 1],\
                            [3*(Rd+Wmix)*(Rd+Wmix),         2*(Rd+Wmix),         1,       0],\
                            [Rd*Rd*Rd,                      Rd*Rd,               Rd,      1]])
            BJJ = np.array([Mdot*Y_[YJJ]/rho/DJJ/(Rd*Rd),\
                            Yinf_[YJJ], \
                            0, \
                            Y_[YJJ]])
            Ycoeff[YJJ,:] = np.linalg.solve(AJJ,BJJ)
        else :
            YbJJ = YJJ
    
    Ycoeff[YbJJ,:] = -np.sum(Ycoeff,axis=0)
    Ycoeff[YbJJ,3] = Ycoeff[YbJJ,3] + 1

    return Ycoeff, Wf, Mdot, YbJJ

def genResFunc(mech,T,P,Rd,Td,Wmix,Yg_,YgII_,YcII,YbII,Yc_inf,Yb_inf,Yg_inf_,dYcdr) :
    def protoResFunc(x) :
        Wbath = x[0] # Weighting factor of bath species
        gas = ct.Solution(mech) 
        Yb = 1 - (1-Wbath)* np.sum(Yg_) / Wbath

        Yp_ = np.concatenate((Yg_,[Yb]))
        YpII_ = np.concatenate((YgII_,[YbII]))
        Yp_inf_ = np.concatenate((Yg_inf_,[Yb_inf]))

        YpNN = len(Yp_)

        Ycoeff, Wf, Mdot, YbJJ = genSpecInfo(dYcdr,Yp_,YpII_,Wmix,mech,T,P,Rd,Td,YcII,YbII,Yc_inf,Yp_inf_)

        Y_ = np.zeros(YpNN+1)
        YII_ = np.concatenate((YpII_,[YcII]))
        
        for YJJ in np.arange(YpNN+1):
            Y_[YJJ] = specProfile(Ycoeff[YJJ,:],Rd,Rd+Wmix)

        gas = setGas(gas,T,P,Y_,YII_)
        rho = gas.density

        Db = gas.mix_diff_coeffs_mass[YbII]
        res = Mdot * Y_[YbJJ]/rho/Db/(Rd*Rd) - 3*Ycoeff[YbJJ,0]*Rd*Rd - 2*Ycoeff[YbJJ,1]*Rd - Ycoeff[YbJJ,2]

        return res

    return protoResFunc

def plot_profiles(r_,T_,Y_,YII_,gas,Rd,drop_name,save_path="profile_plot.png",show_plot=True):
    x_scaled = r_ / Rd

    fig, ax1 = plt.subplots(figsize=(8, 5), dpi=150)
    ax2 = ax1.twinx()

    temp_line, = ax1.plot(x_scaled, T_, color="k", linewidth=2.0, label="Temperature")

    species_to_plot = [(drop_name, "Fuel"), ("O2", "O2"), ("N2", "N2")]
    species_colors = {"Fuel": "tab:red", "O2": "tab:blue", "N2": "tab:green"}
    mf_lines = []

    for spec_name, label in species_to_plot:
        try:
            spec_ii = gas.species_index(spec_name)
        except Exception:
            print("Warning: species '{}' was not found in mechanism; skipping curve.".format(spec_name))
            continue

        yjj_matches = np.where(YII_ == spec_ii)[0]
        if yjj_matches.size == 0:
            print("Warning: species '{}' is not in computed gas profile (YII_); skipping curve.".format(spec_name))
            continue

        yjj = yjj_matches[0]
        line, = ax2.plot(x_scaled, Y_[yjj, :], linewidth=2.0, color=species_colors[label], label=label)
        mf_lines.append(line)

    ax1.set_xlim(1.0, 10.0)
    ax1.set_xlabel("Scaled distance (r/Rd)")
    ax1.set_ylabel("Temperature [K]")
    ax2.set_ylabel("Mass fraction [-]")
    ax2.set_ylim(0.0, 1.0)

    legend_lines = [temp_line] + mf_lines
    if legend_lines:
        legend_labels = [ln.get_label() for ln in legend_lines]
        ax1.legend(legend_lines, legend_labels, loc="best",fontsize=12)

    fig.tight_layout()
    fig.savefig(save_path, dpi=300, bbox_inches="tight")
    print("Saved profile plot to '{}'".format(save_path))

    if show_plot:
        plt.show()
    plt.close(fig)


def solveWriteInitCond(mech,T,P,RH,domainLength,Rd,Wmix,LNN,RNN,bathName,dropName,dYcdr,Td,heatVap,Wbath,far_field_X,fileName='initialCondition.dat',fileName2='initialLiquidCondition.dat',enable_plot=True,plot_file='profile_plot.png',show_plot=True) :
    out=open(fileName,"w")
    XH20 = RH*waterVaporPressure(T)/P
    airWght = (1.0+3.76)/(1.0-XH20)
    # X = "O2:{0:.5e},N2:{1:.5e},H2O:{2:.5e}".format(1.0/airWght,3.76/airWght,XH20)
    # X = "O2:{0:.5e},N2:{1:.5e},{2}:{3:.5e}".format(1.0/airWght,3.76/airWght,dropName,XH20)
    X = far_field_X
    gas=ct.Solution(mech)
    gas.TPX=T,P,X
    
    YgII_ = np.where(gas.Y!=0)[0]
    Yg_ = gas.Y[YgII_]
    
    YcII = gas.species_index(dropName)
    YbII = gas.species_index(bathName)
    
    if np.any(YgII_==YbII) :
        #The bath species should not exist in the guess vector
        YbJJ = np.where(YgII_==YbII)[0]
        Yg_ = np.delete(Yg_,YbJJ)
        YgII_ = np.delete(YgII_,YbJJ)
    
    if np.any(YgII_==YcII) :
        #The droplet component should not exist in the guess vector
        YcJJ = np.where(YgII_==YcII)[0]
        Yg_=np.delete(Yg_,YcJJ)
        YgII_=np.delete(YgII_,YcJJ)
    
    Yc_inf = gas.Y[YcII]
    Yb_inf = gas.Y[YbII]
    Yg_inf_ = Yg_
    
    xGuess = Wbath
    
    resFunc = genResFunc(mech,T,P,Rd,Td,Wmix,Yg_,YgII_,YcII,YbII,Yc_inf,Yb_inf,Yg_inf_,dYcdr)
    
    x_ = fsolve(resFunc,xGuess)
    res_ = resFunc(x_)
    
    Wbath = x_[0] # Weighting factor of bath species
    Yb = 1 - (1-Wbath)* np.sum(Yg_) / Wbath
    
    Yp_ = np.concatenate((Yg_,[Yb]))
    YpII_ = np.concatenate((YgII_,[YbII]))
    Yp_inf_ = np.concatenate((Yg_inf_,[Yb_inf]))
    YII_ = np.concatenate((YpII_,[YcII]))
    
    Ycoeff, Wf, Mdot, YbJJ= genSpecInfo(dYcdr,Yp_,YpII_,Wmix,mech,T,P,Rd,Td,YcII,YbII,Yc_inf,Yp_inf_)
    YNN = len(Ycoeff)
    print("Residuals:")
    print(res_)
    print("Mdot {0}".format(Mdot))
    
    
    Tcoeff = solveTempProfile(Td,T,Mdot,heatVap,gas,YcII,Ycoeff[-1,:],Rd,Wmix)
    
    r_ = np.linspace(Rd,Rd+domainLength,RNN,endpoint=True)
    T_ = specProfile(Tcoeff,r_,Rd+Wmix)
    Y_ = np.zeros([YNN,RNN])

    #fig, ax = plt.subplots()
    #ax2 = ax.twinx(_)
    #ax2.plot(r_,T_,'k')
    for YJJ in np.arange(YNN) :
        Y_[YJJ,:] = specProfile(Ycoeff[YJJ,:],r_,Rd+Wmix)
        #ax.plot(r_,Y_[YJJ,:])
    #ax.plot(r_,np.sum(Y_,axis=0))
    #ax.plot([Wmix+Rd, Wmix+Rd],[0,1],'b--')
    #Yname_ = [gas.species_name(YII) for YII in YII_]
    #Yname_ = np.concatenate((Yname_,["sum","Wmix"]))
    #ax.legend(Yname_)
    #ax2.legend("Temperature")
    #plt.show()
    
    for rII, r in enumerate(r_):
        out.write("%15.6e\t%15.6e\t"%(r,T_[rII]))
        for specII in range(0,gas.n_species):
            if np.any(YII_==specII) :
                YJJ = np.where(YII_==specII)[0]
                Y_[YJJ,rII] = np.max([Y_[YJJ,rII],0])
                out.write("%15.6e\t"%(Y_[YJJ,rII]))
            else:
                out.write("%15.6e\t"%(0.0))
                
        out.write("%15.6e\t"%(gas.P))
        out.write("%15.6e\n"%(Mdot))

    out.close()

    # write liquid phase output file
    out2=open(fileName2,"w")
    rL_ = np.linspace(0.0,Rd,LNN,endpoint=True)
    YL_ = genLiquidMassFracArr(gas,Td,P,dropName)
    for rII, r in enumerate(rL_):
        out2.write("%15.6e\t%15.6e\t"%(r,Td))
        for j in range(gas.n_species):
            out2.write("%15.6e\t"%(YL_[j]))
        out2.write("%15.6e\t"%(gas.P))
        out2.write("%15.6e\n"%(Mdot))

    out2.close()

    if enable_plot:
        plot_profiles(r_,T_,Y_,YII_,gas,Rd,dropName,save_path=plot_file,show_plot=show_plot)


if __name__ == "__main__" :
    fileName = "initialCondition.dat"
    fileName2 = "initialLiquidCondition.dat"
    # mech='./redC7kaust.xml' #Mechanism name
    # mech='./NH3_NC7.xml' #Mechanism name
    mech = './NOx_NC7_IC8_red.xml'
    T=1200.0              #Temperature of ambient air [K]
    P=20.0e0*ct.one_atm     #Pressure [Pa]
    RH = 0.0              #relative humidity
    Rd = 50.0e-6              #Droplet diameter [m]
    domainLength=Rd*50     #Length of domain [m]
    Wmix = Rd * 0.5          #Thickness of mixing layer [m]
    LNN = 501             #Number of points in output initialGuess liquid phase profile
    RNN = 5001             #Number of points in output initialGuess
    bathName = 'N2'        #bath gas name
    dropName = 'NC7H16'       #droplet species name
    dYcdr = -0.5        #Slope of water droplet compenent at droplet surface [1/m]
    Td = 400.0           #Droplet temperature [K]
    # heatVap = 2.260e6      #heat of vaporization of water [J/kg]
    heatVap = latent_heat_heptane(Td) #heat of vaporization of n-heptane @ 298 K and 1 atm [J/kg]
    print("Heat of vaporization of n-heptane @ {} K: {} J/kg".format(Td,heatVap))
    
    far_field_X = "O2:1.0,N2:3.76"
    #far_field_X = "NO2:0.1,O2:20.586,N2:77.443"
    Wbath = 0.75 # Initial Guess for wieghting factor of the bath species at the droplet surface
    
    solveWriteInitCond(mech,T,P,RH,domainLength,Rd,Wmix,LNN,RNN,bathName,dropName,dYcdr,Td,heatVap,Wbath,far_field_X,fileName,fileName2,enable_plot=False,plot_file='profile_plot.png',show_plot=False) 
    
