# Predicting signs at arbitrary positions in a long binary sum

The sum of a fair binary word reveals a little information about its first digit when the log Mahler measure is small. Here we determine the joint conditional probabilities of **any fixed number of digits anywhere in the first half**, to any fixed order. There is no bound on the gaps between selected positions. By reversal the same holds in the last half.

The main step is to give the observer noisy copies of earlier signs. We vary their reliability and evaluate a polynomial at zero reliability. This avoids multiplying an approximation error by the number of positions passed over.

## Statement and consequences

Let $\beta$ be a nontorsion algebraic unit of degree $d$. Use independent fair signs $X_i$ and write

~~~math
       H=\ln M(\beta),\quad \rho=1-e^{-2H},\quad
       Y_n=\sum_{0\le j\lt n}\tfrac12(1+X_j)\beta^j .
~~~

Use the [contracting projection](predicting-the-first-binary-digit-to-every-fixed-order.md#a-smooth-experiment-with-exactly-known-information) onto the real span of the real and imaginary parts of the power sequences of all contracting conjugates. Write $u_j$ for the projected coordinate vectors, $P_{ij}=\langle u_i,u_j\rangle$, $p_i=P_{ii}$, $Z=\sum_{j\ge0}u_jX_j$. In the finite-dimensional span,

~~~math
       \sum_j u_j u_j^{\mathsf T}=I,\qquad u_{j+1}=T u_j,\qquad
       \|T\|\le1,\qquad |\det T|=e^{-H},\qquad p_0=\rho .
~~~

In particular $p_i\le\min(\rho,d/(i+1))$ by monotonicity and trace. We take $H\to0$ with

~~~math
                 d\ln(6n)/n=O_B(\rho^B)
                              \quad\text{for every fixed }B>0.        \tag{1}
~~~

We use the infinite tail of independent signs to compare with $Z$. The sum $Y_n$ determines the finite projection, so $Z$ is determined upon adding this independent tail to the observation.

**Theorem.** Take any nonempty set $S\subseteq[0,n/2]$ of at most $r$ integer positions for fixed $r$. Let

~~~math
       U_S=\mathbb E\left[\prod_{i\in S}X_i\ \middle|\ Y_n\right],
       \qquad w_S=\prod_{i\in S}\sqrt{p_i}.
~~~

For any fixed integer $A\ge2$ and $1\le q<\infty$ there is a polynomial $g_S$ on the projected space, of degree bounded solely in terms of $A,q,r$, with

~~~math
 \boxed{\begin{aligned}
     \|U_S-g_S(Z)\|_{L^q}&\ll\rho^A,
     \\ \|g_S(Z)-\mathcal H_S(Z)\|_{L^q}&\ll \rho\,w_S .
 \end{aligned}}                                                        \tag{2}
~~~

Here the leading polynomial is the mixed Gaussian Hermite polynomial

~~~math
 \mathcal H_S(y)=
 \left[\prod_{i\in S}t_i\right]\exp\left(
       \sum_{i\in S}t_i\langle u_i,y\rangle
                     -\tfrac12\sum_{i,j\in S}P_{ij}t_i t_j\right).
~~~

Brackets denote coefficient extraction. The second bound holds also after a deterministic bounded translation of $Z$, uniformly on any fixed bounded box of translations along a fixed number of bounded vectors, in any fixed number of derivatives in the box parameters. Constants may depend on these fixed data. In particular for a single position and a pair of distinct positions,

~~~math
 \begin{aligned}
       U_{\{i\}}&=\langle u_i,Z\rangle+
                            O_{L^q}(\rho\sqrt{p_i}+\rho^A),
       \\ \mathop{\rm Cov}(X_i,X_j\mid Y_n)&=-P_{ij}
                            +O_{L^q}(\rho\sqrt{p_i p_j}+\rho^A).
 \end{aligned}                                                         \tag{3}
~~~

The second formula follows from (2) for the pair and Hölder for the two singletons. By expanding products of $(1\pm X_i)/2$, (2) determines all the stated conditional probabilities.

For algebraic reductions to an $n$-bit prime the finite-word assertion transfers unchanged. A nonzero difference of binary sums has absolute norm at most $n^d e^{nH}<p$ eventually. The lifting property here is only used for the finite reading. For positions in the other half, reverse the word and use $\beta^{-1}$, which has the same degree and measure.

## A stationary order for giving out noisy signs

Fix $0\le\eta\le\rho$. Independently at each position make a hint $`W_j\in\{-1,1\}`$ with

~~~math
         \Pr(W_j=w\mid X_j=x)=(1+\eta wx)/2 .
~~~

Let $`S_+=S\setminus\{0\}`$. Give each site a delay $L_j$ uniform on $S_+$, independently across sites and independently of the signs and hints. If $S_+$ is empty, take all delays equal to zero. Set $h=\max S$.

The hint for a digit at position $j$ is revealed at time $j-L_j$, and the digit itself at time $j$. At time zero let $\mathcal R$ contain all delays and the hints already revealed, namely those with $L_j>j$. The new hints due at time zero have index set

~~~math
                        B=\{j>0:L_j=j\}\subseteq S_+ .
~~~

We ignore a zero-delay hint when we already learn the digit itself. For the discrete binary word the new data are $A_1=(X_0,(W_j)_{j\in B})$. For the smoothed version let $`D_j=z X_j+\sqrt{1-z^2}\,G_j`$ with independent standard normal scalars $G_j$ independent of everything else. Write

~~~math
        A_z=(D_0,(W_j)_{j\in B}),\qquad Z_z=\sum_{j\ge0}u_jD_j .
~~~

Conditional on $\mathcal R$, all digits are independent and the revealed hints give their signs means $\eta W_j$. For $z<1$ the following information is known exactly,

~~~math
                        I(A_z;Z_z\mid\mathcal R)=H .                  \tag{4}
~~~

Indeed, after revealing $A_z$ the contribution of $D_0$ is known. Subtract it and apply $T^{-1}$ to see the shifted sum. At the remaining sites the hints now known have $L_j\ge j$, precisely the earlier-hint condition after shifting. Averaging over the records gives the same conditional differential entropy as before, with the change $\ln|\det T|$ on undoing the linear map. Any information about index zero is independent of the remaining variables. Conditional entropies are finite by the Gaussian component and finite covariance.

We will also use a second order of revelation in which all hints are already available, $\mathcal R=(W_j)_{j\ge0}$ and $B$ is empty. The same argument gives (4) in this experiment.

## A polynomial likelihood test with the record given

We detail the application of [the weak-bias translation estimate](polynomial-translation-with-weakly-biased-signs.md#statement) to (4). Work conditionally on a fixed record in either experiment. Put $m_j=\mathbb E[X_j\mid\mathcal R]$, so $m_j$ is either zero or $\eta W_j$. Write

~~~math
 \begin{aligned}
             J&=\{0\}\cup B,\qquad
             y=Z_z-z\sum_j m_j u_j,\qquad
             b=\sum_{j\in J}u_j(D_j-zm_j).
 \end{aligned}
~~~

In the all-hints case the series of means converges almost surely over the hints by square summability. The centered background $y-b$ is independent of the marked variables and has precisely the law in the translation lemma. At $z<1$ denote its density by $p$. Use the reference law $\nu$ of independent $A_z$ and background reading. Relative to this law the joint and product-of-marginals densities are respectively

~~~math
       L(A_z,y)=\mathbb E\left[\frac{p(y-b)}{p(y)}
                                         \,\middle|\, A_z\right],
               \qquad R(y)=\mathbb E_{A_z}L(A_z,y) ,
~~~

where the first expectation averages the marked variables at fixed argument $y$. In particular the likelihood ratio of joint to product is $\ell=L/R$.

For an arbitrarily large integer $M$ take the translation polynomial $Q(b,y)$ with mark bound $r+1$ at order $K=8M$, taking $2K\ge r$. Define

~~~math
  Q^*(A_z,y)=\mathbb E[Q(b,y)\mid A_z],\quad
  \bar Q(y)=\mathbb E_{A_z}Q^*(A_z,y),\quad
  g(A_z,y)=Q^*(A_z,y)\sum_{j=0}^{2M}(1-\bar Q(y))^j-1 .                \tag{5}
~~~

Keep $y$ fixed also in these polynomial averages. The centered marked variables have uniform Gaussian tail bounds, and $r$ is fixed. For each fixed $z<1$,

~~~math
                \|\ell-1-g\|_{L^2(R\nu)}\ll_{M,r,z}\rho^{2M}.          \tag{6}
~~~

Indeed both raw density errors are $O(\rho^{8M})$ in $L^2(\nu)$ by conditional Jensen and have bounded moments of all fixed orders for small $\rho$. Also $R$ is bounded below by $\exp(-C_{r,z}\rho)$ by Jensen on the Gaussian translation formula since $\mathbb E b=0$ and $`\mathbb E\|b\|^2=O_r(\rho)`$. Finally $\bar Q-1=O_{L^p}(\rho)$ for each fixed $p$ because the linear term averages to zero. Multiplying the error by $R$ gives the raw joint error, the term $`Q^*(1-\bar Q)^{2M+1}`$ up to sign and the raw marginal error times $g+1$. Hölder and interpolation of the marginal error to $L^4$ give (6).

For all $0\le z\le1$ the polynomial $g$ has $L^p$ norm $O_{M,r,p}(\sqrt\rho)$ under both the joint and the product experiment by the translated moment estimates of the lemma. Take $q_g$ equal to $g$ clipped to $[-1/2,1/2]$. Average over the record in both expectations defining

~~~math
    \mathcal T_z=\mathbb E_{\rm joint}\ln(1+q_g)
                                     -\mathbb E_{\rm product}q_g .
~~~

The product experiment keeps the record and resamples the new data independently of the observation **given that record**. For fixed $z<1$, (4) and (6) give $\mathcal T_z=H+O_{M,r,z}(\rho^M)$. Indeed the relative entropy loss is at most twice the squared $L^2$ error against the clipped predictor, by the chi-squared bound for the entropy tangent error.

Replace $q_g$ in the second expectation by $g$ and the logarithm in the first by its Taylor polynomial through degree $2M$ in $g$. This costs $O_{M,r}(\rho^M)$ uniformly up to $z=1$. On $|g|\le1/2$ use Taylor's formula and elsewhere the moment of order $2M+2$. The resulting expression is a polynomial in $z$ of degree bounded solely in terms of $M,r$. In (5) the digit $D_0$ itself is supplied, so it need never be used to condition the hidden sign $X_0$. At the other marked sites we only condition on binary hints, whose sign laws are independent of $z$. Thus the marked averages are polynomials in $D_0,z$ with the hints fixed. In the final moments only even powers of the Gaussian scale survive. Series limits and averaging over records preserve the degree bound by interpolation at finitely many points, using the uniform moment estimates.

As in the [first digit interpolation](predicting-the-first-binary-digit-to-every-fixed-order.md#interpolating-an-entropy-test), interpolate from distinct fixed points of $[0,1/2]$ to one. For **both** experiments we obtain

~~~math
                         \mathcal T_1=H+O_{M,r}(\rho^M).               \tag{7}
~~~

## An entropy bound independent of the delay

Put $F_l=\mathsf H(Y_l\mid\mathcal R)$ in the delay experiment and $`F_l^*=\mathsf H(Y_l\mid(W_j)_{j\ge0})`$ in the all-hints experiment. At $z=1$ the test can be evaluated given $Y_l$ and the signs in the tail from $l$ on. When the marked set lies before $l$, this tail is independent of the word and the new data given the record. Thus the test gives a lower bound for the conditional information about the new data in $Y_l$ alone.

In the all-hints experiment, shifting the sum after reading $X_0$ gives

~~~math
        F_l^*-F_{l-1}^*=I(X_0;Y_l\mid(W_j)_{j\ge0})
                         \ge H-O_{M,r}(\rho^M) \qquad(l\ge1)
~~~

by (7). In particular $`F_h\ge F_h^*\ge h(H-O_{M,r}(\rho^M))`$. In the delay experiment shifting as in (4) gives

~~~math
            F_l-F_{l-1}=I(A_1;Y_l\mid\mathcal R)\qquad(l>h).
~~~

These increments decrease weakly with $l$ past $h$, since the next term then adds independent noise conditionally on the record. The [embedding box bound](two-limiting-profiles-for-the-forced-first-power.md#information-at-the-first-position) gives $F_n\le nH+d\ln(8(1+n))$. Hence (1) and $h\le n/2$ give

~~~math
           I(A_1;Y_n\mid\mathcal R)\le\frac{F_n-F_h}{n-h}
                                      \le H+O_{M,r}(\rho^M).          \tag{8}
~~~

This is why even a very long delay costs only a bounded factor.

In the joint experiment with word reading and tail the likelihood ratio relative to the conditional product is

~~~math
      \ell_n=\frac{\Pr(A_1\mid Y_n,\mathcal R)}{\Pr(A_1\mid\mathcal R)} .
~~~

Here the ratio is evaluated at the supplied new data. It lies between zero and $4\cdot 2^r$, since all newly supplied hints are independent fair signs given the record, and each possible first sign has conditional probability at least $1/4$. The second derivative of $t\ln t$ on the interior of this interval is at least $1/(4\cdot 2^r)$. Consequently (7) and (8) bound the mean squared error of $1+q_g$ against $\ell_n$ in the product experiment by $O_{M,r}(\rho^M)$. Removing the clipping with the moment estimates gives

~~~math
         \|\ell_n-1-g\|_{L^2({\rm product})}\ll_{M,r}\rho^{M/2}.       \tag{9}
~~~

## Extracting the selected signs

Condition the delays on $B=S_+$. The probability of this event is $s^{-s}$ for $s=|S_+|>0$ and one for $s=0$, so (9) persists with an adjusted constant. Now $`J=S\cup\{0\}`$ is fixed. Integrate (9) over fresh new data given the record with the reading and tail held fixed, multiplying by

~~~math
           \phi(A_1)=X_0^{\mathbf1_{\{0\in S\}}}\prod_{j\in S_+}W_j .
~~~

The integral against $\ell_n$ is $\eta^s\mathbb E[\prod_{i\in S} X_i\mid Y_n,\mathcal R]$, by independence of the incoming hint noises. The integral against $1+g$ equals $\eta^s R_{\eta,\mathcal R}(Z)$, with

~~~math
  R_{\eta,\mathcal R}(Z)=
    \mathbb E_J\left[\left(\prod_{i\in S}X_i\right)Q(b,y)\right]
                 \sum_{j=0}^{2M}(1-\bar Q(y))^j .                     \tag{10}
~~~

Here $y=Z-\sum_i m_i u_i$ is held fixed, $b=\sum_{i\in J}u_i(X_i-m_i)$, and $\mathbb E_J$ integrates fresh marked signs with means $m_i$. This identity follows by integrating each incoming hint conditionally on its marked sign.

For $\eta>0$ divide by $\eta^s$, and condition the resulting approximation on $Y_n$ and the tail. The tower property on the first expression gives $U_S$, because the delays are independent of the signs and the tail is independent of the prefix and record. The second expression becomes a polynomial $\mathcal P_\eta$ in $\eta$ of degree bounded in terms of $M,r$ alone, with coefficients depending on the reading and tail. Indeed, first hold the entire true sign sequence fixed. Formula (10) has bounded total degree in $\eta$ and the finitely many revealed hints, regardless of their number, by the translation lemma and the fixed size of $J$. To average any monomial over the hints replace each odd power of $W_i$ by $\eta X_i$ and each even power by one. The remaining averages over delays and over true signs given the reading and tail are independent of $\eta$. Thus on a common probability space,

~~~math
                  \|U_S-\mathcal P_\eta\|_2
                          \ll_{M,r}\eta^{-s}\rho^{M/2}.
~~~

At zero reliability (10) is independent of the record since $J$ is fixed and all means vanish. So $\mathcal P_0=g_S(Z)$ given by (10) with zero means. Interpolating to zero from sufficiently many fixed fractions of $\rho$ in $[\rho/2,\rho]$ costs a bounded factor and yields

~~~math
                      \|U_S-g_S(Z)\|_2\ll_{M,r}\rho^{M/2-s}.           \tag{11}
~~~

The polynomial has uniformly bounded moments of every fixed order by the lemma. Since $|U_S|\le1$, interpolation with a higher moment and choice of $M$ sufficiently large in terms of $A,q,r$ prove the first assertion of (2).

## The leading term

In (10) at zero means a monomial of $Q_l$ survives the marked average only if it uses every label in $S$ an odd number of times and every other label in $J$ an even number of times. Each occurrence of a label $i$ contributes a factor $\sqrt{p_i}$ in the norm bound. Indeed polarize the homogeneous estimate of the translation lemma on the corresponding **unit** vectors and then restore the lengths. All estimates hold in every fixed moment also at bounded deterministic translations by that lemma.

At $l=|S|$ the factorial cancels the permutations and gives the contraction of $W_l$ with the vectors $u_i$ for $i\in S$, up to $O_{L^q}(\rho w_S)$. All remaining degrees have at least two extra slots and contribute $O_{L^q}(\rho w_S)$. The multiplier in (10) is $1+O_{L^q}(\rho)$ since the linear term in $\bar Q$ vanishes.

Finally compare the generating function of $W_l$ with that of Gaussian Hermite polynomials in the unit directions. The covariance deficit from the removed sites has norm at most $(r+1)\rho$. Odd cumulants vanish. Every fixed cumulant of order at least four in these directions is $O_r(\rho)$ with the constant also depending on the order. Use the frame bound and Cauchy–Schwarz on two factors and the bound $\sqrt\rho$ on all the others. Expanding the two generating functions through degree $l$ and restoring the lengths gives exactly the second assertion of (2). Interpolate the polynomials in the bounded translation parameters on a fixed finite grid to obtain the same result with derivatives. This proves the theorem.
