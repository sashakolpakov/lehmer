# Polynomial approximation to translation on a smoothed sum of signs

We need a polynomial approximation to the change of density under a small translation. The coefficients must depend polynomially on the amount of smoothing. All error bounds below are independent of the dimension and the number of summands. The [first binary digit argument](predicting-the-first-binary-digit-to-every-fixed-order.md) uses this polynomial dependence to remove the smoothing.

## The approximation

Let $V$ be a finite-dimensional real Euclidean space. Let $u_i\in V$ be a finite or countable family with

~~~math
                \sum_i u_i u_i^{\mathsf T}=I,\qquad
                \|u_i\|^2\le\rho<1.
~~~

For independent fair signs $X_i$ and an independent standard Gaussian vector $G$, write

~~~math
              Z_z=z\sum_i u_i X_i+\sqrt{1-z^2}\,G,\qquad 0\le z\le1 .
~~~

Write $W_{m,z}$ for the symmetric tensor polynomials defined at the origin by

~~~math
         \frac{\exp(\langle t,y\rangle)}
                   {\mathbb E\exp(\langle t,Z_z\rangle)}
           =\sum_{m\ge0}\frac{\langle W_{m,z}(y),t^{\otimes m}\rangle}{m!}.
~~~

Thus $W_0=1$, $W_1=y$ and $W_2=y^{\otimes2}-I$. Their coefficients are polynomials in $z$ of bounded degree at each order, because moments are. All tensor norms are Euclidean in orthonormal coordinates.

**Lemma.** Fix an integer $A\ge2$ and $b\in V$ of norm at most $2\sqrt\rho$. There are polynomials $P_{r,z}(y)$ for $1\le r\le2A$, of degree in $(z,y)$ bounded in terms of $A$, with

~~~math
    P_{r,z}(y)=\langle b^{\otimes r}, W_{r,z}(y)\rangle+
       \sum_m\langle C_{m,r}(z), W_{m,z}(y)\rangle ,
       \qquad \sum_m\|C_{m,r}(z)\|\ll_A\rho^{1+r/2}.                   \tag{1}
~~~

The coefficient estimate holds for $0\le z\le1$. Let $D$ be independent of $Z_z$ with $\mathbb E e^{tD}\le e^{t^2/2}$ for real $t$. For fixed $z<1$ let $p_z$ be the density of $Z_z$. As $\rho\to0$,

~~~math
  \left\|\frac{p_z(Z_z-bD)}{p_z(Z_z)}-
        \left(1+\sum_{r=1}^{2A}\frac{D^r}{r!}P_{r,z}(Z_z)\right)
     \right\|_{L^2}\ll_{A,z}\rho^A.                                   \tag{2}
~~~

The density ratio and polynomial have bounded moments of every fixed order for fixed $z<1$ and sufficiently small $\rho$ depending on the order. The same polynomials work at every $z<1$. No estimate on the density is claimed at $z=1$.

## Bounds for the polynomial tensors

Suppress $z$ from the notation. For any tensor $C$ of order $m$ and $1\le p<\infty$,

~~~math
                 \|\langle C,W_m(Z)\rangle\|_{L^p}
                                 \ll_{m,p}\|C\| .                      \tag{3}
~~~

Here all indices of $W_m$ are contracted. If $C$ has additional output indices the same estimate holds with the Euclidean norm on them. For the second moment write $Z$ as a sum of independent scalar signs and normals times the columns $v_i$ of the combined matrix $`[z u_i,\sqrt{1-z^2}\,I]`$. Its rows are orthonormal. Expand the normalized generating function as a product of scalar normalized generating functions. Each positive order scalar coefficient is centered and has bounded second moment at bounded order. The terms indexed by ordered tuples $(i_1,\ldots,i_m)$ with different sets of indices are orthogonal by independence. At most $m^m$ tuples have the same set of indices. Cauchy–Schwarz on each set bounds the second moment by a constant times

~~~math
               \sum_{i_1,\ldots,i_m}
                 |\langle C,v_{i_1}\otimes\cdots\otimes v_{i_m}\rangle|^2
                          =\|C\|^2.
~~~

For completeness the $L^{2p}$ norm of a polynomial of degree at most $m$ in signs and Gaussian coordinates is at most $(2p-1)^{m/2}$ times its $L^2$ norm for integers $p\ge1$. For signs use
$\mathbb E_X|a+Xb|^{2p}\le(a^2+(2p-1)b^2)^p$
by the binomial coefficients. Apply the triangle inequality in $L^p$ and induct on the number of signs, using degree at most $m-1$ for $b$. For Gaussians approximate by independent normalized sums of signs and take moments. The vector version follows by summing squares in $L^p$. These arguments extend to countable families by moment convergence, using square summability in each fixed dimension. One may also replace omitted sign terms by independent Gaussians with their covariance and take the limit.

Derivatives of $W_m$ are given by differentiating its generating function. In particular a directional derivative in $u$ contracts one of its indices against $u$, leaving $m$ times $W_{m-1}$ in the remaining indices. Formula (3) therefore also bounds each fixed tensor derivative after contraction against $C$.

## Derivative tests and a cancellation

Use a smooth compactly supported scalar test $f$ and put

~~~math
        F_{m,r}(C)=
             \mathbb E\langle C,W_m(Z)\otimes\nabla^r f(Z)\rangle .
~~~

For fixed $z<1$, these functionals satisfy

~~~math
             |F_{m,r}(C)|\ll_{m,r,z}\|C\|\,\|f(Z)\|_2.                \tag{4}
~~~

Indeed one may integrate all derivatives against the Gaussian coordinates. For a random tensor $B$ of order $s$ the required inequality is

~~~math
  |\mathbb E\langle B,\nabla^s f(Z)\rangle|
     \le C_s(1-z^2)^{-s/2}\|f(Z)\|_2
                        \sum_{j=0}^s\|\nabla_G^j B\|_2 .             \tag{5}
~~~

For one index the Gaussian adjoint is $\delta B=\sum_i(G_i B_i-\partial_i B_i)$. Integration by parts gives
$`\|\delta B\|_2^2=\|B\|_2^2+\sum_{ij}\mathbb E(\partial_i B_j)(\partial_j B_i)\le\|B\|_2^2+\|\nabla_G B\|_2^2`$.
Also $\partial_i\delta B=B_i+\delta(\partial_i B)$. Iteration proves (5), including additional tensor indices and independent variables. We use it only for polynomials and products of polynomials with exponentials of linear functions. Taking $B$ to be the contraction of $C$ with $W_m(Z)$ proves (4) by (3).

Write $c_s$ for the coefficient of $t^s$ in $\tanh t$. For an integer $S>m+2$, Taylor expansion of a sign in a smooth function $h$ gives

~~~math
 \begin{aligned}
 \mathbb E[Z h(Z)]
    ={}&\mathbb E[\nabla h(Z)]
        +\sum_{3\le s\lt S,\ s\ {\rm odd}} c_s z^{s+1}
                   \sum_i u_i\mathbb E[\partial_{u_i}^s h(Z)]
       \\ &+z^{S+1}\sum_i u_i\int_{-1}^1
              \mathbb E[\partial_{u_i}^S h(Z-zX_i u_i+ztu_i)]\,d\nu_S(t).
 \end{aligned}                                                         \tag{6}
~~~

Here $\nu_S$ is a signed measure of bounded variation depending only on $S$. In one variable the functional on $g$ given by $\mathbb E[Xg(X)]-\sum_{1\le s<S}c_s\mathbb E g^{(s)}(X)$ vanishes on polynomials of degree below $S$ by $\sinh t=\tanh(t)\cosh t$. Taylor expansion about zero with integral remainder gives the indicated measure. Condition on everything except one sign, then add the Gaussian contribution by integration by parts. The linear terms combine by the frame identity.

Take $r\ge1$. Apply (6) to $W_m(Z)\otimes\nabla^{r-1}f(Z)$ componentwise and contract the leading vector index against the distinguished derivative index of $C$. On the left use the exact multiplication formula for $y\otimes W_m(y)$. It follows by differentiating the normalized generating function in $t$. Besides $W_{m+1}$, it gives terms from the derivative of the log moment generating function,

~~~math
           t+\sum_{s\ge3,\ s\ {\rm odd}}c_s z^{s+1}
                                  \sum_i u_i\langle u_i,t\rangle^s .
~~~

Only $s\le m$ can contribute. They give exactly the terms on the right of (6) in which **all** derivatives hit $W_m$, including the linear term. Indeed $s$ such derivatives give the factor $`(m)_s=m!/(m-s)!`$ and contract $s$ of the polynomial indices. Cancel these terms. The linear term with its derivative hitting $f$ is $F_{m,r}(C)$. Solving for it gives

~~~math
 \begin{aligned}
 F_{m,r}(C)={}&F_{m+1,r-1}(C')
 \\ &-\sum_{3\le s\lt S,\ s\ {\rm odd}} c_s z^{s+1}
           \sum_{\ell=0}^{\min(m,s-1)}
             \binom{s}{\ell}(m)_\ell
             F_{m-\ell,r-1+s-\ell}(C_{s,\ell})+\mathcal R .
 \end{aligned}                                                         \tag{7}
~~~

One can symmetrize the polynomial and derivative slots separately before this calculation. In $C'$ move the distinguished derivative index to the polynomial slots. In $C_{s,\ell}$ contract it and $\ell$ polynomial indices with $u_i$, append $s-\ell$ derivative indices $u_i$, and sum over $i$. Thus

~~~math
          \|C'\|\le\|C\|,\qquad
          \|C_{s,\ell}\|\le\rho^{(s-1)/2}\|C\| .                      \tag{8}
~~~

For any $q\ge1$, the map $a\mapsto\sum_i a_i u_i^{\otimes q}$ has norm at most $\rho^{(q-1)/2}$ on $\ell^2$. Indeed first attach $q-1$ copies to each scalar and apply the original frame map on the label index. This works also for tensor coefficients. Apply the adjoint with $q=1+\ell$ and then the map with $q=s-\ell$ to get (8).

## Controlling the remainder independently of dimension

We claim

~~~math
            |\mathcal R|\ll_{m,r,S,z}\rho^{(S-1)/2}
                                        \|C\|\,\|f(Z)\|_2 .           \tag{9}
~~~

Split the $S$ derivatives in (6) with $\ell\le m$ on $W_m$ and $S-\ell\ge1$ on $f$. Fix the integration variable $t$. Return to the unshifted argument $Z$ by translating the Gaussian variable, conditional on the signs. This inserts the factor

~~~math
         L_i=\exp(\langle G,h_i\rangle-\|h_i\|^2/2),
               \qquad h_i=\frac{z(t-X_i)}{\sqrt{1-z^2}}u_i .
~~~

Its Gaussian derivatives of each fixed order have uniformly bounded fourth moments in tensor norm since $`\|h_i\|\le 2z/\sqrt{1-z^2}`$. Let $B_i$ be $C$ contracted on just the distinguished slot against $u_i$, so $`\sum_i\|B_i\|^2=\|C\|^2`$. After contracting also the $\ell$ slots against $u_i$ and the remaining polynomial slots against $W_{m-\ell}(Z)$, denote the resulting tensor by $A_i$. By (3) its Gaussian derivatives of each fixed order have $L^4$ norm $`O_{m,r,S}(\rho^{\ell/2}\|B_i\|)`$. Up to fixed coefficients and permutations the tensor paired with $\nabla^{r-1+S-\ell} f(Z)$ is

~~~math
                   \sum_i L_i A_i\otimes u_i^{\otimes(S-\ell)} .
~~~

The same frame bound used in (8), applied pointwise after each Gaussian differentiation, followed by Cauchy–Schwarz on the two factors in $L_i A_i$, bounds each fixed derivative in $L^2$ by

~~~math
             C_{m,r,S,z}\rho^{(S-\ell-1)/2}
                         \left(\sum_i \rho^\ell\|B_i\|^2\right)^{1/2}.
~~~

This proves (9) by (5) and integration against $\nu_S$. For infinite families the same bound with the sum restricted to a tail gives convergence. The derivative identities can equivalently be obtained by first replacing the unused tail by a Gaussian of the same covariance.

## Removing the derivatives

Start at $F_{0,r}(b^{\otimes r})$ and iterate (7). Assign cost zero to the first term and cost $(s-1)/2$ to a term from index $s$. Stop a branch when the derivative order reaches zero or when accumulated cost is at least $A$. Before stopping, the total number of tensor indices is at most $r+2A$, since a positive cost step increases it by at most twice the cost. Choose $S=4A+2r+5$ throughout. The tree is finite of bounded size because a zero cost step lowers the derivative order.

By (4), (8) and (9) the stopped terms of cost at least $A$ and all remainders together contribute $`O_{A,z}(\rho^A\|b\|^r\|f(Z)\|_2)`$. The other terms give a polynomial $P_{r,z}$ with (1). The only zero cost path moves every derivative index into $W_r$. In particular

~~~math
  \left|\mathbb E\left[\partial_b^r f(Z)-P_{r,z}(Z) f(Z)\right]\right|
             \ll_{A,z}\rho^A\|b\|^r\|f(Z)\|_2 .                       \tag{10}
~~~

By Gaussian integration by parts the density of this derivative functional relative to the law of $Z$ is the conditional expectation given $Z$ of

~~~math
       (\|b\|/\sqrt{1-z^2})^r
                \mathop{\mathrm{He}}_r(\langle G,b/\|b\|\rangle),
~~~

using the probabilists' Hermite polynomials. The case $b=0$ is immediate. Smooth compactly supported functions are dense in $L^2$ of the law, so (10) gives the $L^2$ approximation of this conditional expectation.

We may realize $D$ independently of all signs and $G$, since only its joint law with $Z$ occurs in (2). Finally translate the Gaussian in $Z$ by $bD$ and condition on $Z,D$. The density ratio in (2) is the conditional expectation of

~~~math
       \exp\left(\frac{D\langle G,b\rangle}{\sqrt{1-z^2}}
                  -\frac{D^2\|b\|^2}{2(1-z^2)}\right).
~~~

Expanding in Hermite polynomials through order $2A$ gives precisely the derivative functionals with weights $D^r/r!$. By orthogonality the mean squared tail before conditioning is

~~~math
          \sum_{r>2A}\frac{\mathbb E D^{2r}}{r!}
                    \left(\frac{\|b\|^2}{1-z^2}\right)^r
                              \ll_{A,z}\rho^{2A+1}.
~~~

Indeed the assumed moment generating function bound gives $\mathbb E|D|^{2r}\le 2^{r+1}r!$ by integrating its Gaussian tail bound. The same exponential expression has every fixed moment bounded for $\rho$ sufficiently small. Apply (10) and (3) to finish the proof of (2).
