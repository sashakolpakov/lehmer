# Recovering one half from a total and Frobenius readings

Take two binary polynomials $A,B$ of degree below $n$. The first $r$ Hasse readings of the combined word $A+Z^n B$ leave an ambiguity of log size comparable to $r^2 Q$ in the readings of $A$ at a selected near-minimum. Ordinary values of $A$ at powers of the multiplier can remove the entire ambiguity. We give an exact sufficient threshold and a second threshold, often smaller, for recovery with at most $\exp(o(Q))$ possibilities.

The second estimate resolves one coefficient at a time. Its proof uses a lattice of pairs with zero total. The expanding eigenvalues of translation through one block subtract the full linear measure term from the cost of a derivative.

## The experiment at one prime

Assume uniform exponential growth fails. Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion), at primes $p$ of bit length $n=2^j$, with multiplier $y$. Put

~~~math
 \begin{gathered}
 U_i(A)=A(y+v)\bmod v^i,\qquad Z_i=U_i(A+Z^nB),
 \qquad V_{q,s}(A)=A(y^q+v)\bmod v^s,

 \\ S_{i,w}=\ln\#\{U_i(F):F\text{ binary of degree below }w\},
 \qquad S_i=S_{i,n},\qquad S_0=0,

 \\ S=S_1,\qquad Q_i=2S_i-S_{i,2n},\qquad Q=Q_1,\qquad
 \rho=S/n,\qquad T=\ln(1/\rho),

 \\ R=\lfloor\rho^{-1/6}/T^7\rfloor,\qquad
 \Delta=Q\rho^{1/15},\qquad 1\le r\le R+1 .
 \end{gathered}
~~~

Here $Z$ is the polynomial variable and $Z_i$ denotes an observed total. The empty reading is constant. The possible pairs of readings are counted without multiplicity of binary representations.

**Theorem 1.** Put $M=\lfloor\rho^{-1/2}\rfloor$ and let $\mathcal P$ be the set of all primes in $[M,4M]$. The vector of **all** ordinary values $(A(y^q))_{q\in\mathcal P}$ has log support $O(n/T)$. For every subset $\mathcal D\subseteq\mathcal P$ satisfying

~~~math
                     \sum_{q\in\mathcal D}\ln q>r\ln n                 \tag{1}
~~~

the values on $\mathcal D$ determine $U_r(A)$ exactly given $Z_r$. The statement holds even for the worst choice of the surviving primes. The recovery conclusion also holds with a sum of $s_q\ln q$ on the left when $V_{q,s_q}$ replaces each ordinary value and $s_q d\ln n=o(n)$ uniformly, with $d$ the degree of the lifting unit.

In particular if $\rho=o((\ln j)^{21}/j^3)$ there are $\gg \rho^{-1/3}T^7/j$ **pairwise disjoint** sets of ordinary values each sufficient for the full range of $r$. This number tends to infinity. At $\rho\ll(\ln j/j)^3$ there are at least a constant times $(\ln j)^6$ such sets. Outside these ranges (1) can be empty for the ordinary values.

For the finer estimate let $L_r$ be the log of the largest number of possible $U_r(A)$ given

~~~math
                           W_r=(Z_r,U_{r-1}(A)).
~~~

In particular $W_1$ just gives the ordinary total. Write $K_i=S_i-S_{i-1}$.

**Theorem 2.** Uniformly,

~~~math
 \begin{aligned}
    L_r&=K_r-S+Q+O(rQ/T)\asymp rQ,
       & Q_r&\asymp r^2Q.
 \end{aligned}                                                       \tag{2}
~~~

The maximum log ambiguity in $U_r(A)$ given $Z_r$ alone is $Q_r+O(\Delta)$. Choose any primes $q\le 4\rho^{-1/2}$ with positive integers $s_q$ and put

~~~math
             m=\prod_q q^{s_q},\qquad \ell=d\ln m .
~~~

For $\ell=O(rQ)$, the maximum log ambiguity given $W_r$ and all $V_{q,s_q}(A)$ is at most

~~~math
                         (L_r-\ell)_++O(\Delta).                     \tag{3}
~~~

This upper bound is attained up to $O(\Delta)$ by a function of those data taking at most $m^d$ values in addition to $W_r$. No additional observation with this alphabet size can improve the bound by more than $O(\Delta)$. The full power readings can reveal more.

For any sufficiently large absolute $C$, if $\ell\ge CrQ$ then the maximum log ambiguity given just $Z_r$ and all the power readings is $O(\Delta)$, even without the lower readings of $A$. This last assertion requires no upper bound on $\ell$. In particular $O(rQ/d)$ coefficients at $y^2$ suffice for this list size. The alphabet bound above concerns the compressed observation. The full vector of derivatives at $y^2$ need not have a small support by the argument here.

## Exact recovery

Let $\beta$ be the lifting unit, $P$ its monic minimal polynomial of degree $d$, $H=\ln M(P)$ its log measure and $P_q$ the monic minimal polynomial of $\beta^q$. From the [selection bounds (3)](each-additional-derivative-costs-more-than-the-previous-one.md#identifying-all-the-collisions) and [degree preservation (4)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width),

~~~math
 \begin{gathered}
 H\sim\rho,\qquad Q\ll S/j,\qquad d\ll Q\rho^{1/3}/T,\qquad
 rd\ll\Delta,\qquad \rho\gg(\ln j/j)^3,

          \\ \deg P_q=d,\qquad \ln M(P_q)=qH\qquad(q\le4\rho^{-1/2}).
 \end{gathered}
~~~

Thus $P$ and the $P_q$ are distinct and pairwise coprime. The [norm test](each-additional-derivative-costs-more-than-the-previous-one.md#identifying-all-the-collisions) identifies equalities of $U_r$ on binary words of length up to $2n$ with equalities of integral remainders modulo $P^r$. For $V_{q,s_q}$ at length $n$, equalities similarly lift to remainders modulo $P_q^{s_q}$, since the log norm bound on each nonzero Hasse coefficient of a difference is at most

~~~math
                         n q H + s_q d\ln n=o(n).
~~~

This applies also in (3) since $s_q d\ln n\ll r Q j\ll r S=o(n)$. Frobenius on the elementary symmetric functions of the conjugates gives $P_q\equiv P\bmod q$. Consequently

~~~math
      G=\prod_q P_q^{s_q}
          \quad\text{satisfies}\quad G(\beta)\in m\mathbb Z[\beta].
                                                                         \tag{4}
~~~

Suppose two inputs agree on $Z_r$ and the auxiliary readings. Write $D,E$ for their signed differences in the two blocks. Then $P^r$ divides $D+Z^n E$ and $G$ divides $D$. If $P^r$ does not divide $D$, take the exact multiplicity $i<r$ of $P$ in $D$. Then $P^i$ also divides $E$ and $G$ divides $D/P^i$. At any conjugate $z$ of $\beta$,

~~~math
            D^{[i]}(z)=-z^n E^{[i]}(z),
       \qquad D^{[i]}(z)=P'(z)^i(D/P^i)(z),
~~~

where brackets denote Hasse coefficients. The nonzero algebraic integer $\beta^{-n} D^{[i]}(\beta)$ is divisible by $m$ by (4) and the unit property. Its conjugate at $z$ has absolute value at most $n^{i+1}$. Indeed for $|z|\le1$ use $-E^{[i]}(z)$ and for $|z|>1$ use $z^{-n} D^{[i]}(z)$. Taking norms gives $m^d\le n^{(i+1)d}$, contradicting (1).

There is also a stronger sufficient condition. Put $`D_P=|\mathop{\mathrm{disc}}P|`$. In the same argument keep the factor $P'(\beta)^i$ in the integer divisibility and sum the absolute Hasse coefficients using $\sum_{j=0}^{n-1}\binom ji=\binom n{i+1}$. The product of the values of $G$ contributes its entire resultant. Thus an ambiguity would require

~~~math
          m^d D_P^i\le|\mathop{\mathrm{Res}}(P,G)|D_P^i
                            \le\binom n{i+1}^d
                       \qquad\text{for some }0\le i\lt r .
~~~

Reversing the outer inequality strictly at every such $i$ therefore suffices, even if (1) is unavailable.

The [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) give $\sum_{q\in\mathcal P}\ln q\asymp M$ and $\sum_{q\in\mathcal P}q\ll M^2/\ln M$. Hence the [joint ordinary upper bound (2)](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) gives log support $O(n/T)$. When $M/(R\ln n)\to\infty$, successively taking primes until (1) first holds at $r=R+1$ gives $\gg M/(R\ln n)$ disjoint sets. This ratio is comparable to $\rho^{-1/3}T^7/j$, proving the stated ranges since $T\asymp\ln j$ there.

## The cost of one more coefficient at the cut

Put $K_{i,w}=S_{i,w}-S_{i-1,w}$ and $c_i=K_i-nH$. The [curvature estimates](each-additional-derivative-costs-more-than-the-previous-one.md#extracting-the-curvature) give

~~~math
 \begin{aligned}
         c_1&=Q+O(Q/T), & c_{i+1}-c_i&\asymp Q,

         \\ K_{i,2n}-K_i-nH&=O(iQ/T),&
         Q_i-Q_{i-1}&=c_i+O(iQ/T).
 \end{aligned} \tag{5}
~~~

For clarity, the first estimate follows by subtracting the width $n$ estimates for $S$ and $Q$ in (6)–(7) of the cited argument. For the second line compare the second differences at $w=n$ and $2n$. Formula (4) there is uniform at both widths. The same projection estimate gives (6) there with $w$ in place of $n$ and the corresponding radial term linear in $i$. The [Gram second difference (1)](second-differences-of-the-gram-determinant-in-root-multiplicity.md#the-estimate) therefore gives

~~~math
  K_{i+1,w}-K_{i,w}
       =2E_P(\lfloor w/i\rfloor-d)-2dH+O(Q/T),
~~~

where $E_P(k)$ is the log volume of $k$ consecutive coefficient shifts less $kH$. Here $E_P(2n)\ll Q$, $\ln(n/(id))\gg T$ and $id+\Delta\ll Q/T$. The two values of the excess differ by $O(Q/T)$ by the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Sum from $1$ to $i-1$ and use $K_{1,2n}-K_1-nH=S-Q-nH$. This proves (5), including $Q_r\asymp r^2Q$ by summation.

Use the ring $\Lambda=\mathbb Z[Z]/(P^r)$, $\theta=Z\bmod P^r$, $g=rd$ and $J_i=P^i\Lambda$. Equip both copies of $\Lambda$ with the same Lewis metric at width $w$, for $n\le w\le n+g$. By the [chain calculation (8) and its proof](each-additional-derivative-costs-more-than-the-previous-one.md#counting-in-the-chain-of-ideals),

~~~math
            -\ln\det_w J_i=S_r-S_i+O(\Delta).                         \tag{6}
~~~

At width $n$ all binary readings have norm at most $\sqrt g$ and the first $g$ powers give a basis of norm at most one per vector. Apply the [additive image and fiber calculation (1)](linear-equations-on-several-binary-words.md#a-lattice-calculation) to the two copies with these binary sets. Thus for each additive observation with kernel $N\subseteq\Lambda^2$ the log maximum fiber equals

~~~math
       F_n(N)+O(\Delta),\qquad
       F_w(N)=\max_{D\subseteq N}(-\ln\det_w D),
~~~

over all sublattices including zero. The log image size equals $2S_r-F_n(N)+O(\Delta)$. In particular for the total alone the log maximum fiber is $Q_r+O(\Delta)$. A pair at fixed total is determined by its first component, since $\theta$ is a unit.

The observation $W_r$ has kernel $\mathcal G(J_{r-1})$, where

~~~math
              \mathcal G(L)=\{(x,-\theta^{-n}x):x\in L\}.
~~~

The number of observed values of $W_r$ is at most $\exp(S_{r,2n}+Q_{r-1}+O(\Delta))$. Indeed the lower total is determined by $Z_r$ and we have just bounded the maximum number of lower pairs given that total. Consequently

~~~math
             L_r\ge Q_r-Q_{r-1}-O(\Delta)
                      \ge c_r-O(rQ/T).                              \tag{7}
~~~

## Translation through one full block

For every finite-index ideal $L$ of $\Lambda$ and $0\le i\le r$ we claim

~~~math
 F_n(\mathcal G(L\cap J_i))
  \le\max_{i\le t\le r}
     \left\{\sum_{a=t+1}^r c_a-\ln[J_t:J_t\cap L]\right\}
      +O(\Delta).                                                    \tag{8}
~~~

For the proof use the [two contractions](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) from width $w$ to $w+1$, the identity and simultaneous multiplication by $\theta$. Both preserve the graph constraint, keeping the shift $n$ fixed. The greatest-rank optimizer at the next width contains both images of the preceding one. The objective is nondecreasing. Within $g$ steps some optimizer has invariant rational span, since otherwise the rank increases strictly up to full rank. Projecting to the first coordinate, this span must be $(P^t)$ over the rationals for some $t\ge i$, by irreducibility. Saturation inside the graph gives exactly $\mathcal G(L\cap J_t)$ at that width.

On the real span of $J_t$, the graph map multiplies volumes by $\prod_b(1+\sigma_b^2)^{1/2}$, where $\sigma_b$ are the singular values of $\theta^{-n}$ in the width $w$ metric. This product dominates the product of the moduli of its eigenvalues outside the unit circle. Indeed the operator norm on the corresponding exterior power dominates the spectral radius. The eigenvalues are $z^{-n}$ over the roots of $P$, each $r-t$ times, by the successive quotients $J_a/J_{a+1}$. The expanding product is $\exp((r-t)nH)$ since the product of the root moduli is one. Together with (6) and the index this proves (8).

Taking $i=r-1$ and $L=\Lambda$ gives $L_r\le c_r+O(\Delta)$. Now (5) and (7) prove (2).

## A residue with the optimal alphabet size

Write the remainder of $A$ modulo $P^r$ uniquely in the form $\sum_{i=0}^{r-1} a_iP^i$, with $\deg a_i<d$. Given the lower readings, reveal the coefficient vector of $a_{r-1}$ modulo $m$. This takes at most $m^d$ values. It is determined by $W_r$ and the auxiliary readings. Indeed two matching inputs have $P^{r-1}\mid D$ and $G\mid D$, hence $G\mid D/P^{r-1}$. By (4), $(D/P^{r-1})(\beta)$ belongs to $m\mathbb Z[\beta]$, which is exactly agreement of the revealed residues because the lower remainders match.

The new kernel is $\mathcal G(mJ_{r-1})$. Its only possible invariant rational spans in the preceding optimizer argument are zero and the full graph on $J_{r-1}$. At the width $w$ with an invariant optimizer, the full graph trial has minus log covolume at most

~~~math
                      F_w(\mathcal G(J_{r-1}))-\ell.
~~~

We have $F_w(\mathcal G(J_{r-1}))\le L_r+O(\Delta)$ uniformly. Indeed the same additive fiber calculation applies at width $w$ by (6), with the graph shift still fixed at $n$. Partition by the extra bits in the two blocks. Each part is a translate of the width $n$ problem on integral remainders, so the maximum fiber grows by a factor at most $2^{2g}$. This comparison uses only remainders, even if the shifted blocks now overlap.

We obtain (3) for the residue observation and hence for the full power readings. Conversely the largest fiber of $W_r$ splits into at most $m^d$ parts under any additional observation of this alphabet size. At least one part retains $\exp((L_r-\ell)_+)$ distinct first components, proving optimality to the stated precision.

Finally suppose $\ell\ge CrQ$. Keep powers one exponent at a time until the threshold is first met. The overshoot is $O(dT)=o(Q)$, so the lifting argument applies. For this truncated list, use $L=G\Lambda$ in (8). Coprimality gives $J_t\cap L=GJ_t$ by monic division, and

~~~math
      \ln[J_t:GJ_t]=(r-t)\ln|\mathop{\mathrm{Res}}(P,G)|
                         \ge(r-t)\ell
~~~

where $\ell$ now refers to the truncated list. Indeed multiplication by $G$ on each successive quotient has determinant equal to the norm of $G(\beta)$, and (4) gives the lower bound. Since $\max_{a\le r}c_a\ll rQ$, the maximum in (8) at $i=0$ is zero for sufficiently large $C$. On a fiber of $Z_r$ and the retained auxiliary readings, the first components agree modulo $G\Lambda$. Applying the additive fiber calculation to the total and this residue proves the last assertion of Theorem 2.

## Conditional dependence of disjoint prime lists

Draw $U_r(A),U_r(B)$ independently and uniformly on the sets of distinct readings. Choose any binary representatives, even randomly. For two disjoint lists of powers with observations $V,V'$ each meeting (1),

~~~math
                   \mathsf I(V;V'\mid Z_r)\ge Q_r .
~~~

Indeed $\mathsf H(U_r(A)\mid Z_r)=2S_r-\mathsf H(Z_r)\ge Q_r$, since the other reading is determined by these two data. Each list determines $U_r(A)$ given $Z_r$, so conditional data processing applies. For lists each meeting $\ell\ge CrQ$ in Theorem 2 the lower bound is $Q_r-O(\Delta)$, by subtracting the two conditional entropies of $U_r(A)$ given the respective lists and $Z_r$.

The lower bound requires the shared observation $Z_r$. We have no opposing upper bound on that conditional dependence that would rule out the selected near-minima.
