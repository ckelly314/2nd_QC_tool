"""
File: weighted_least_squares.py
-----------------------------

Calculate rates using a weighted least-squares model,
weighting each point by the inverse of its percent error —
in other words, by its reliability.
"""

import pandas as pd
import statsmodels.formula.api as sm
import numpy as np


def wls(data=None, xvar=None, yvar=None, errorvar=None, printout=False):
    """
    Calculate a weighted least squares regression,
    using inverse error as weights.
    
    Inputs:
    data = Pandas DataFrame object containing x, y, and error variables
    xvar = name of column (str) containing x variable
    yvar = name of column (str) containing y variable
    errorvar = name of column (str) containing error to use as weights
    printout = Bool. If True, prints out WLS results
    
    Outputs:
    m = WLS slope
    b = WLS intercept
    merr = WLS slope error
    berr = WLS intercept error
    mp = WLS slope p-value
    bp = WLS intercept p-value
    rsq = WLS R-squared
    """
    
    # put x and y into a pandas DataFrame, and the weights into a Series
    ws = pd.DataFrame({
        'x': data[xvar],
        'y': data[yvar]
    })
    weights = pd.Series(np.abs(data[errorvar])) # take the absolute value of error to use for weight
    
    # weights are the inverse of error (bigger error = smaller weight)
    wls_fit = sm.wls('y ~ x', data=ws, weights=1 / weights).fit()

    b, m = wls_fit.params # get slope and intercept
    berr, merr = wls_fit.bse # get standard error of the slope and intercept
    bp, mp = wls_fit.pvalues # get p-values for slope and intercept
    rsq = wls_fit.rsquared # get R-squared

    if printout==True: # print out statsmodels' nice lil summmary if you want
        print(wls_fit.summary())

    return (m, b, merr, berr, mp, bp, rsq)
    