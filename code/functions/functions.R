

######## Competition functions ###################################
# michaelis mentin
MM_function = function(M_s, M_ns) {(Vmax*M_s)/(KM+M_ns+M_s)}

# michaelis menten kinetics - desolve ode model
simplified_competition.model <- function(t, y, parms)  # Single partial immune class (RPS)                       
{with(as.list(parms),	# allows the parameter file parms to be as a list
      {  
        y = pmax(y,0)         # avoid negative values (not ideal but ok)
        
        # map the state variables
        Ms = y[1]
        Mns = y[2]
        Rs = y[3]
        Rns = y[4]
        Ls = y[5]
        Lns = y[6]
        
        # make empty variables for the derivatives
        dMs = NaN
        dMns = NaN
        dRs = NaN
        dRns = NaN
        dLs = NaN
        dLns = NaN
        
        #####################################
        # define time dependent functions   #
        #####################################
        # exponential growth rate of Ms at time t
        r = function(t) {if(t < tp) {r0 - alpha*t}
          else 0} #define time-varying r(t) - increase that slows and is then dominated by decay rate
        
        # calculate Re at time t
        Re = RT - Rs - Rns # total number of receptors - those bound to specific ab - those bound to nonspecific ab
        
        #####################################
        #	 calculate the derivatives
        dMs = r(t)*Ms - d_mu*Ms  # specific Ab production and decay
        dMns = 0 
        dRs = k1*Ms*Re - k2*Rs
        dRns = k1*Re*Mns - k2*Rns
        dLs = k2*Rs - d_L*Ls
        dLns = k2*Rns - d_L*Lns
        
        # output the derivatives
        dy=c(dMs, dMns, dRs, dRns, dLs, dLns) #vector of derivatives 
        
        return(list(dy)) #lists vector and returns
      }
) 
} 

################

##################### B cell response models ################################################################
# B cell response with memory cell compartment
bcell.model <- function(t, y, parms)  # B cell recruitment, delayed class switching, and antibody production
{with(as.list(parms),	# allows the parameter file parms to be as a list
      {
        y = pmax(y,0)         # avoid negative values (not ideal but ok)
        
        # map the state variables
        N = y[1] # naive cells
        Ey = y[2] # Young ef response
        Eo = y[3] # Old ef response
        EA = y[4] # class-switched EF response
        G = y[5] # class-switched germinal center response
        M = y[6] # class-switched memory
        P = y[7] # class-switched plasma cells
        A = y[8] # IgA antibodies
        
        # make empty variables for the derivatives
        dN = NaN
        dEy = NaN
        dEo = NaN
        dEA = NaN
        dG = NaN
        dM = NaN
        dP = NaN
        dA = NaN
        
        #####################################
        # define time dependent functions   #
        #####################################
        # flux of cells from Ey to Eo at time t, i.e the cohort recruited from N at t - tau,
        # expanded by g_tau while it waited. Zero before tau (no cohort has waited long enough)
        X = function(t) {if(t < tau) {0}
          else g_tau*sigma*N0*exp(-sigma*(t - tau))}
        
        #####################################
        #	 calculate the derivatives
        dN = - sigma*N                                                    # recruitment out of the naive pool
        dEy = sigma*N + r_E*Ey - X(t)                                    # young E: recruited, dividing, cannot switch yet
        dEo = X(t) + r_E*(1 - k*f_EG - k*f_EA)*Eo                        # old E: eligible to switch
        dEA = k*r_E*f_EA*Eo + r_E*(1 - k*f_AP - k*f_AG)*EA + k*r_M*f_MA*M
        dG = k*r_E*f_EG*Eo + k*r_E*f_AG*EA + r_G*(1 - k*f_GP - k*f_GM)*G + k*r_M*f_MG*M
        dM = k*r_G*f_GM*G + r_M*(1 - k*f_MG - k*f_MA)*M
        dP = k*r_E*f_AP*EA + k*r_G*f_GP*G - d*P                          # plasma cells: produced by division, lost at rate d
        dA = alpha*P - d_A*A                                             # antibody production and decay
        
        # output the derivatives
        dy=c(dN, dEy, dEo, dEA, dG, dM, dP, dA) #vector of derivatives
        
        return(list(dy)) #lists vector and returns
      }
  )
}

# model including quiescent plasma cell compartment, Q
bcell.inducible.model <- function(t, y, parms)  # as bcell.model, plus quiescent plasma cells Q
{with(as.list(parms),	# allows the parameter file parms to be as a list
      {
        y = pmax(y,0)         # avoid negative values (not ideal but ok)
        
        # map the state variables
        N = y[1] # naive cells
        Ey = y[2] # Young ef response
        Eo = y[3] # Old ef response
        EA = y[4] # class-switched EF response
        G = y[5] # class-switched germinal center response
        M = y[6] # class-switched memory
        P = y[7] # class-switched plasma cells (secreting)
        Q = y[8] # quiescent plasma cells (not secreting)
        A = y[9] # IgA antibodies
        
        # make empty variables for the derivatives
        dN = NaN
        dEy = NaN
        dEo = NaN
        dEA = NaN
        dG = NaN
        dM = NaN
        dP = NaN
        dQ = NaN
        dA = NaN
        
        #####################################
        # define time dependent functions   #
        #####################################
        # flux of cells from Ey to Eo at time t, i.e the cohort recruited from N at t - tau,
        # expanded by g_tau while it waited. Zero before tau (no cohort has waited long enough)
        X = function(t) {if(t < tau) {0}
          else g_tau*sigma*N0*exp(-sigma*(t - tau))}
        
        #####################################
        #	 calculate the derivatives
        dN = - sigma*N                                                    # recruitment out of the naive pool
        dEy = sigma*N + r_E*Ey - X(t)                                    # young E: recruited, dividing, cannot switch yet
        dEo = X(t) + r_E*(1 - k*f_EG - k*f_EA)*Eo                        # old E: eligible to switch
        dEA = k*r_E*f_EA*Eo + r_E*(1 - k*f_AP - k*f_AG)*EA + k*r_M*f_MA*M
        dG = k*r_E*f_EG*Eo + k*r_E*f_AG*EA + r_G*(1 - k*f_GP - k*f_GM)*G + k*r_M*f_MG*M
        dM = k*r_G*f_GM*G + r_M*(1 - k*f_MG - k*f_MA)*M
        dP = k*r_E*f_AP*EA + k*r_G*f_GP*G - q*P + p*Q                   # plasma cells: produced, go quiescent, re-induced (no death)
        dQ = q*P - p*Q                                                   # quiescent plasma cells
        dA = alpha*P - d_A*A                                             # antibody production (P only) and decay
        
        # output the derivatives
        dy=c(dN, dEy, dEo, dEA, dG, dM, dP, dQ, dA) #vector of derivatives
        
        return(list(dy)) #lists vector and returns
      }
  )
}
