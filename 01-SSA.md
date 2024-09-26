## SSA. Background.
### Construction of a trajectory matrix 
One starts the SSA with the construction of trajectory matrix $X$, which columns represent lagged vectors, i.e each columns is a shifted version of the original time series.
The main parameters here are $N$-the length of the original time series, $L$ - **window size** and $2 \leq L \leq N/2$ and $L \in \mathbb{N} $. 
Each subseries $[f_i, f_{i+1},...,f_i, f_{i+L-1}]$ for $i=0,1,..N-L$ forms a column vector of the trajectory matrix $X$. Thus, one obtains a trajectory matrix $X$ of a size $L\times N-L+1$(because we start indexing with zero). The difference $K= N-L+1$, hence, denotes the number of column vectors.

```math
X =
\begin{bmatrix}
f_0 & f_1 &f_2 & f_3 &\dots & f_{N-L}\\\
f_1 & f_2 &f_3 & f_4 &\dots & f_{N-L+1}\\\
f_2 & f_3 &f_4 & f_5 &\dots & f_{N-L+2}\\\
\vdots & \vdots &\vdots & \vdots &\vdots & \vdots\\\
f_{L-1}& f_{L} &f_{L+1} & f_{L+2} &\dots & f_{N-1}
\end{bmatrix}
```

It is clear that the elements of the anti-diagonals are equal. This a **Hankel** matrix.
### Decomposition of the Trajectory Matrix X

The second step is to decompose $X$. There exist several options, here the focus set on the __SVD decomposition__ and the __Eigendecomposition__.
1. __SVD Decomposition__

This option is used primarly when the time series is not too long, because SVD is computationally intensive algorithm. It becomes critical especially for the MSSA, where the trajectory matrix becomes extremly high-dimensional, because of  stacking of trajectory matrices for each time series.
Now, back to SVD in SSA, the formula for SVD is defined as follows:
```math
X=U \Sigma V^T
```
where:

- $U$ is an $L \times L$ unitary matrix containing the orthonormal set of __left singular vectors__ of  $X$ as columns
- $\Sigma$ is an $L \times K$ rectangular diagonal matrix containing __singular values__ of $X$ in the descending order 
- $V^T$ is an $K \times K$ unitary matrix containing the orthonormal set of __right singular vectors__ of $X$ as columns.

The SVD of the trajectory matrix can be also formulated as follows:
```math
X = \sum^{d-1}_{i=0}\sigma_iU_iV_i^T = \sum^{d-1}_{i=0}{X_i}
```
where:
- $\{\sigma_i,U_i,V_i\}$ it the $i^{th}$ **eigentriple** of the SVD
- $\sigma_i$ is the $i^{th}$  singular value, is a scaling factor that determines the **relative importance of the eigentriple**  
- $U_i$ is a vector representing the $i^{th}$ column of $U$, which spans the **column** space of $X$
- $`V_i`$ is a vector representing the $i^{th}$ column of $V$, which spans the **row** space of $X$
  
- $d$, such that $d \leq L$, is a **rank** of the trajectory matrix $X$.
  It can be regarded as the instrinsic dimensionality of the time series' trajectory space
- $X_i=\sigma_iU_iV_i^T$ is the $i^{th}$ **elementary matrix**

2. __Randomized SVD__
   This techinque is used for the approximation of the classic SVD and primarly used for **SSA** with large $N$ and in case of **MSSA** where $X$ is high-dimensional because of stacking of trajectory matrices of each  considered time series. It reduces dimensionality of $U$ up to $L-1 \times L-1$.
  
  

The computation of the $i^{th}$ **elementary matrix** $X_i$ is the same as for the SVD decomposition procedure, and $`X = \sum^{d-1}_{i=0}{X_i}`$ holds as well.

### Eigentriple grouping and elementary matrix separation
The following step is to group the elementary matrices $X_i$ according to 3 conditions, usually in 3 components(trend, seasonal, noise components):

1. **Visual inspection of elementary matrices**

   Matrices without patterns are referred as the trend component, while seasonal and noise components are associated with repeating patterns. The most frequent alterations of the pattern are indicators of the noise component.
2.  **Eigenvalue importance/contribution and shape of eigenvectors $U$**

    This combines considering the shape of eigenvectors $U$ and relative contribution of eigenvalues. The most important $`\sigma_i`$-s are associated with the ternd component. The related eignevectors demonstrate absence of periodicity and clear trend, while seasonal and noice components have a great deal lesser contribution and periodicity.

4.  **Weighted Correlation between components**
    
    This approach is frequently used for the automatic eigentriple grouping. It is obviuous, that the most correlated components $X_i$ have more in common than decorrelated or negatively correlated ones.

### Time Series Reconstruction
### Forecasting