import numpy as np
import scipy.optimize as optim
import scipy.integrate as pyinteg
import scipy.stats as pystats

def log_pnorm(x): 
    return np.log(pystats.norm.cdf(x))

def log_dnorm(x):
    return np.log(pystats.norm.pdf(x))

def get_hs(first_samps = None, psi1 = 0, psi2 = 0.1, K = 2,
           alpha = 0.05, beta = 0.2, tol = 1e-8, 
           hd_start = [0.1, 0.1, 2, 2]):

    p = {"psi1": psi1, "psi2": psi2, "K": K, "alpha": alpha, "beta": beta}

    if first_samps is None:  # if no first_samps, treat as if all are equal to 1
        samp_vars = np.ones(K)
        samp_ps = np.ones(K)/K
    else:
        samp_vars = [np.var(i) for i in first_samps]
        samp_ps = np.ones(len(first_samps)) / len(first_samps)

  
    # functions for retrieving the alpha and beta implied by the solution: 
    def integrand1(t, h1, h2, d1, d2, psi1, psi2, K):
        return np.exp((K-1)*log_pnorm(t + h1*d1*(psi2 - psi1)/psi2) + log_pnorm(h2*d2/(h1*d1)*t - 2*h2 + 2 * h2 * d2) + log_dnorm(t))
    
    
    def integrand2(t, h1, h2, d1, d2, psi1, psi2, K):
        return np.exp((K-1)*log_pnorm(t) + log_pnorm(h2*d2/(h1*d1)*t - 2*h2) + log_dnorm(t))
    

    def integrated1(h1, h2, d1, d2, psi1, psi2, K):
        def integrand(t):
            return integrand1(t, h1=h1, d1=d1, h2=h2, d2=d2, psi1=psi1, psi2=psi2, K=K)
        
        lo = h1 * (1 - d1)
    
        return pyinteg.quad(integrand, a = lo, b = np.inf)
    
    
    def integrated2(h1, h2, d1, d2, psi1, psi2, K):
        def integrand(t):
            return integrand2(t, h1=h1, d1=d1, h2=h2, d2=d2, psi1=psi1, psi2=psi2, K=K)
        
        lo = h1
        return pyinteg.quad(integrand, a = lo, b = np.inf)


    # Define the objective function
    def loss(hd):
        h1, h2, d1, d2 = hd 
            
        return(h1*h1*d1*d1 * np.sum(samp_vars) + h2*h2*d2*d2*np.average(samp_vars, weights = samp_ps))
  
    # Define the constraint functions
    def constr_beta(hd):
        
        h1, h2, d1, d2 = hd
        
        # define mu1, mu2, mu3 and sd2: 
        mu1 = -h1 * d1 * (psi2 - psi1)/psi2
        mu2 = 2 * h1 * d1 * (1/d2 - 1)
        sd2 = h1 * d1 / (h2 * d2)
        mu3 = 2 * h1 * d1 / d2
        
        # integrand funcs:    
        def integrand1(t):
            return pystats.norm.cdf(t, loc=mu1, scale = 1)**(K-1) * pystats.norm.cdf(t, loc = mu2, scale = sd2) * pystats.norm.pdf(t)
        
        # integrate: 
        grated = pyinteg.quad(integrand1, h1 * (1 - d1), np.inf)[0]
        
        return grated - (1 - beta)

    def constr_alpha(hd): 
        
        h1, h2, d1, d2 = hd
        
        # define mu1, mu2, mu3 and sd2: 
        mu1 = -h1 * d1 * (psi2 - psi1)/psi2
        mu2 = 2 * h1 * d1 * (1/d2 - 1)
        sd2 = h1 * d1 / (h2 * d2)
        mu3 = 2 * h1 * d1 / d2

        # integrand func: 
        def integrand2(t):
            return pystats.norm.cdf(t)**(K-1) * pystats.norm.cdf(t, loc = mu3, scale = sd2) * pystats.norm.pdf(t)
        

        # integrate: 
        grated = pyinteg.quad(integrand2, h1, np.inf)[0]

        return(K * grated - alpha)

    # define constraints as dictionaries
    constraints = [{'type': 'eq', 'fun': constr_beta},
                    {'type': 'eq', 'fun': constr_alpha}]
                    
    # define acceptable support for h1, h2, d1 and d2      
    bounds = [(0, None), (0, None), (6, 18), (1, 18)]
                    
    
    # minimize the expected sample size while constraining the system of equations.
    sol = optim.minimize(fun = loss, x0 = hd_start, method = "SLSQP",
                          constraints = constraints, bounds = bounds) 
    
    # unpack h
    h1 = sol.x[0]
    h2 = sol.x[1]
    d1 = sol.x[2]
    d2 = sol.x[3]

    # save solution in output: 
    p['h1'] = h1
    p['h2'] = h2
    p['d1'] = d1
    p['d2'] = d2
    
    # get solve loss
    p['solve_loss'] = sol.fun
    
    # Get the values of alpha and power that the left sides of the equations provide.
    p['alphaback'] = K*integrated2(h1, h2, d1, d2, psi1, psi2, K)[0]
    p['betaback'] = 1-integrated1(h1, h2, d1, d2, psi1, psi2, K)[0]
    
    # set error and error message to nothing. Not handling errors since this 
    # branch of the code does not try many combinations.
    p['error'] = 0 
    p['error_message'] = ''

    return p
