"""
File: ordinary_least_squares.py
-----------------------------

Calculate rates using a weighted least-squares model,
weighting each point by the inverse of its percent error —
in other words, by its reliability.
"""

import pandas as pd
import statsmodels.formula.api as sm
import numpy as np


def ols(data=None, xvar=None, yvar=None, printout=False):
    """
    Calculate an ordinary least squares regression.
    
    Inputs:
    data = Pandas DataFrame object containing x, y, and error variables
    xvar = name of column (str) containing x variable
    yvar = name of column (str) containing y variable
    printout = Bool. If True, prints out OLS results
    
    Outputs:
    m = OLS slope
    b = OLS intercept
    merr = OLS slope error
    berr = OLS intercept error
    mp = OLS slope p-value
    bp = OLS intercept p-value
    rsq = OLS R-squared
    """
    
    # put x and y into a pandas DataFrame, and the weights into a Series
    ws = pd.DataFrame({
        'x': data[xvar],
        'y': data[yvar]
    })
    
    ols_fit = sm.ols('y ~ x', data=ws).fit()

    b, m = ols_fit.params # get slope and intercept
    berr, merr = ols_fit.bse # get standard error of the slope and intercept
    bp, mp = ols_fit.pvalues # get p-values for slope and intercept
    rsq = ols_fit.rsquared # get R-squared

    if printout==True: # print out statsmodels' nice lil summmary if you want
        print(ols_fit.summary())

    return (m, b, merr, berr, mp, bp, rsq)
    