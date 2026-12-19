# Resampling one leg of an ordinary return to count matches

At every odd prime and every eligible multiplier, the sum of the [matching fractions](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) is bounded below by a constant times $1/\sqrt m$ for a test on $m$ sites. We resample the first of the two binary words, keeping the log mass of the cut state within one unit. This gives an exponential lower bound that works even when the entropy cost of the block diverges. Applying it on the middle half of the word removes the logarithmic loss from the [interior entropy argument](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#entropy-of-the-transitions-at-interior-cuts).

For all eligible multipliers at every sufficiently large prime, the loss at displacement one is at least a constant times the **three-halves power** of $\ln\ln n/\ln n$, where $n$ is the bit length. For each small-measure unit at all sufficiently large admitting primes we obtain a lower bound of order $\sqrt{\ln(m)/m}$ for the sum of the two matching statistics at every block length $m\ge2$. The latter result allows the prime threshold to depend on the unit. This distinction matters in the [square root test](a-square-root-test-for-matches-at-every-large-block-length.md).

## Statements

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $\ell=n+1$ and $y\in\mathbb F_p^\times$. Use independent fair binary pairs $(U_j,V_j)$ on sites $0\le j\lt\ell$ in reading order. Starting at zero, multiply by $y$ and add $U_j-V_j$ at site $j$. Condition on a final zero, called a return. Write

~~~math
    h=-\ell^{-1}\ln\Pr(\text{return}),\qquad
    q_s=\Pr(U_s=V_s\mid\text{return}),\qquad
    w_s=q_s\Big/\sum_j q_j .
~~~

Let $\mu_s$ be the state law just after site $s$ under the return, and $m_s$ the corresponding law given also $U_s=V_s$. For any probability $\nu$ put $L_\nu(a)=\sum_x\min(\nu(x),\nu(x+a))$. At $m\ge1$ use an independent ordinary difference $a=\sum_{i\lt m}y^i\xi_i$ with each $\xi_i$ a difference of two fair bits. Then

~~~math
 J_y(m)=\sum_s w_s\mathbb E_a L_{m_s}(a),\qquad
 D_y(m)=\sum_s w_s\max_{0\le i\lt m}(1-L_{m_s}(y^i)).
~~~

These are precisely the fractions $J,D$ of the match test. Indeed $q_s$ is proportional to $Z_s$ there and $m_s=F_s/Z_s$. We have $1/2\le q_s\le1$ by the [omitted-site autocorrelation inequality](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#a-square-of-four-weights).

**Uniform bound.** Suppose $y$ has order at least $n$. Put $D=D_y(1)$. Then, with absolute positive constants,

~~~math
  \boxed{\begin{aligned}
     J_y(m)&\ge c\exp(-C mD^2\ln(2/D)) &&(1\le m\le\ell/8),
     \\ J_y(m)+D_y(m)&\gg 1/\sqrt m &&(m\ge1).
  \end{aligned}}                                                     \tag{A}
~~~

**Theorem 1.** Put $b=mh$. For every $p,y,m$,

~~~math
 \boxed{\begin{aligned}
        J_y(m)&\gg e^{-3b}/(1+b),
        \\ J_y(m)+D_y(m)&\gg e^{-3b/2}/(1+b),
        \\ (J_y(m)+D_y(m))(J_{y^{-1}}(m)+D_{y^{-1}}(m))
                           &\gg e^{-2b}/(1+b)^2 .
 \end{aligned}}                                                       \tag{1}
~~~

When digit reversal preserves the set of returning words, we have

~~~math
               J_y(m)+D_y(m)\gg e^{-b}/(1+b).                         \tag{2}
~~~

In (1) and (2) every occurrence of $J+D$ can be replaced by $J+h$. All constants are absolute.

**Theorem 2.** At every sufficiently large prime and every $y$ of order at least $n$,

~~~math
 \boxed{\displaystyle
      D_y(1)\gg
          \min\left\{\frac1{\ln n},\sqrt{H_{n-1}}\right\}
                   \gg \left(\frac{\ln\ln n}{\ln n}\right)^{3/2}.}     \tag{3}
~~~

Here $H_{n-1}$ is the least log measure of a nontorsion algebraic unit of degree below $n$. For every fixed nontorsion algebraic unit $\beta$ of sufficiently small log measure $H$, at every sufficiently large prime admitting reduction $\beta\mapsto y$, simultaneously for every integer $m\ge2$,

~~~math
                    \boxed{\displaystyle
                       J_y(m)+D_y(m)\gg\sqrt{\frac{\ln m}{m}}.}        \tag{4}
~~~

The threshold on $p$ in (4) may depend on $\beta$, and the implicit constant does not. For $r=\max_\sigma\ln|\sigma\beta|$ and any fixed $0\lt \alpha\le1$,

~~~math
 r\ge\alpha H\quad\Longrightarrow\quad
    J_y(m)+D_y(m)\gg_\alpha
       m^{-\eta}(\ln m)^{3\eta-1},\qquad \eta=\frac1{2(1+\alpha)} .    \tag{5}
~~~

## Matching two copies of one leg

Use a general finite joint law of an initial state $I$ and binary words $U,V$ of length $m$. Suppose the final state is

~~~math
              X=y^m I+B(U)-B(V),\qquad
          B(U)=\sum_{j=1}^m y^{m-j} U_j .
~~~

There is no independence assumption. Denote its law by $\nu$ and use $\mathsf H$ for Shannon entropy in nats. For a word or pair of words $W$, let $\delta(W\mid A)$ be its conditional entropy deficit relative to uniform bits, the number of bits times $\ln2$ less $\mathsf H(W\mid A)$. Put

~~~math
                   c=\delta(U\mid X)+\delta(U\mid I,V).
~~~

We claim that

~~~math
                 \mathbb E_a L_\nu(a)\gg e^{-c}/(1+c).                \tag{6}
~~~

The displacement on the left still uses two independent uniform binary words.

Write $Y=y^m I-B(V)$ and let $\zeta$ be its law. The pairs $(X,U)$ and $(Y,U)$ determine each other. Consequently, at sampled values,

~~~math
     \ln\nu(X)-\ln\zeta(Y)=
                \ln\Pr(U\mid Y)-\ln\Pr(U\mid X).
~~~

For any conditioning variable $A$ the expectation of $|\ln(2^m\Pr(U\mid A))|$ is at most $\delta(U\mid A)+2/\mathrm e$. Indeed the negative part has expectation at most $1/\mathrm e$ by $x\ln(1/x)\le1/\mathrm e$ on $[0,1]$ under the reference law. Since $\delta(U\mid Y)\le\delta(U\mid I,V)$, the integer

~~~math
                 N=\lfloor\ln\nu(X)\rfloor-\lfloor\ln\zeta(Y)\rfloor
~~~

has $\mathbb E|N|\le c+3$ and $\mathsf H(N)\le\ln(1+c)+O(1)$. The entropy estimate follows by comparison with the law on integers proportional to $\exp(-|j|/(1+c))$.

Resample $U'$ independently given $(I,V,N)$ from the conditional law of $U$. Write $X'=Y+B(U')$. The two output log masses differ by at most one since $N$ is the same. The relative entropy of the resulting $(X,U,U')$ against $\nu$ times two independent uniform words is

~~~math
 \begin{aligned}
  \delta(U\mid X)+\delta(U'\mid X,U)
    &\le \delta(U\mid X)+\delta(U'\mid I,V,N)
      = c+\mathsf H(N\mid I,V).
 \end{aligned}
~~~

Here $X$ is a function of $(I,V,U)$ and $N$ is determined by the same data. The reference law therefore assigns at least $\exp(-c-\mathsf H(N))$ mass to the event $\nu(X+B(U')-B(U))\ge e^{-1}\nu(X)$, by relative entropy on that event and its complement. This gives (6) on taking the smaller of the two masses. Binning just the log masses keeps the coefficient of $c$ equal to one.

## Averaging over the phases

Concatenate independent length-$`\ell`$ returning pairs and use a uniform phase as in the [stationary clock construction](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words). At phase $s$ take the last $m$ pairs, including the digit at $s$, as $(U,V)$, and take $I$ just before them. The final state $X$ has law $\mu_s$. The clock is fixed within each application of (6). Put

~~~math
            f_s=\delta(U,V\mid I),\qquad g_s=\delta(U,V\mid X).
~~~

Both average to $b$ over the uniform phases. Indeed the future conditioned pairs depend on the past only through the state and the phase, since the remaining constraint is the specified final sum. The same holds in reverse. The chain rule over the $\ell$ phases costs exactly $\ell h$ in either direction, since a full returning pair is uniform on its allowed set. Every phase occurs $m$ times on summing the blocks, even when they cross a word boundary.

Complementing and exchanging the two words preserves each signed digit. Thus $\delta(U\mid X)=\delta(V\mid X)\le g_s/2$. The cost in (6) is exactly

~~~math
           c_s=f_s+\delta(U\mid X)-\delta(V\mid I).
~~~

In particular $\bar c_y=\ell^{-1}\sum_s c_s\le3b/2$. For the inverse multiplier the reversed pair process is the returning process. The reverse state corresponding to $x$ is $-yx$, since for $x'=yx+j$ one has $-yx=y^{-1}(-yx')+j$. Reversing the block therefore exchanges the two conditional deficits after the term $f_s$, using also the complement and exchange symmetry. Thus

~~~math
             \bar c_y+\bar c_{y^{-1}}=2b .
~~~

If returns are preserved by digit reversal at $y$ itself, the forward and reverse processes also have the same digit law at $y$. Conditional deficits given a boundary state equal those given the entire past or future, respectively, by the Markov property. Hence $\bar c_y=b$ in this case. By (6) and convexity of $e^{-x}/(1+x)$ for $x\ge0$,

~~~math
      \frac1\ell\sum_s\mathbb E_a L_{\mu_s}(a)
                          \gg e^{-\bar c_y}/(1+b).                    \tag{7}
~~~

To transfer this to the omitted law let $q_s(x)$ be the reverse probability of an incoming zero at $X=x$. Then $m_s(x)=\mu_s(x)q_s(x)/q_s$. Under $\mu_s$ the event $q_s(x)<1/4$ has probability $O(g_s^{(1)})$, where $g_s^{(1)}$ denotes the reverse deficit for a block of one digit pair. This follows by grouping the conditional law according to equality of the bits and applying Pinsker's inequality. Outside that event $\mu_s(x)\le4m_s(x)$. In a match at a fixed displacement either endpoint in the exceptional set costs at most its exceptional mass. Therefore the left side of (7) is at most $8J_y(m)+O(h)$. Finally $D_y(m)\gg h$ by the [one-bit estimate](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) at length $\ell$, since $-\ln\Pr(\text{return})=\ell h$ and $w_s\ge1/(2\ell)$. This proves the last two bounds of (1) and proves (2).

For the first bound in (1) apply (6) directly to the path conditioned on equality of the last pair of bits. Its output law is $m_s$. Denote the new deficits by primes. The chain rule separating the conditioning event from its complement gives

~~~math
        q_s f'_s\le f_s+\ln2,\qquad q_s g'_s\le g_s+\ln2 .
~~~

In fact the average of the two conditioned deficits on the event and its complement increases by the conditional entropy of the event, at most $\ln2$. Complementing and exchanging still preserves the conditioning. Thus $`c'_s\le f'_s+g'_s/2`$. Averaging with $w_s$ and using $\sum_s q_s\ge\ell/2$ gives cost at most $3b+3\ln2$. Another application of convexity proves the claim.

## Resampling at interior cuts

To prove (A) use the [interior entropy estimate (12) and the first bound in (1)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#entropy-of-the-transitions-at-interior-cuts). In the numbering $1,\ldots,\ell$ used there, the forward and reverse one-site entropy charges $h_j^+,h_j^-$ satisfy

~~~math
  \ell D^2\gg1,\qquad
   \sum_{\ell/4\le j\le3\ell/4}(h_j^++h_j^-)
                            \ll \ell D^2\ln(2/D).
~~~

These charges are unchanged when using the bit pair instead of its signed difference, since the conditional distribution of the pair given the digit is the original one. Take $m\le\ell/8$ and use only $s$ with $\ell/2\le s+1\le3\ell/4$. This set of cuts has total weight bounded below by an absolute constant. Each of their blocks lies inside the middle half and its two deficits before forcing the incoming zero are

~~~math
       f_s=\sum_{j=s+2-m}^{s+1} h_j^+,\qquad
       g_s=\sum_{j=s+2-m}^{s+1} h_j^- .
~~~

By the last argument of the preceding section, the conditioned cost $`c'_s`$ satisfies $`q_s c'_s\le f_s+g_s/2+(3/2)\ln2`$. Each one-site charge occurs at most $m$ times. Thus the weighted mean of $`c'_s`$ restricted to these cuts is $O(1+mD^2\ln(2/D))$. Apply (6) and convexity on these cuts, using $e^{-x}/(1+x)\ge e^{-2x}$, to prove the first bound in (A).

For $m>\ell/8$ use $\ell D^2\gg1$ and $D_y(m)\ge D$. Otherwise take $\delta>0$ sufficiently small. If $D\lt \delta/\sqrt m$, then $mD^2\ln(2/D)\le\delta^2\ln(2\sqrt m/\delta)$ by monotonicity, so the first bound gives $J_y(m)\gg 1/\sqrt m$. In the other case $D_y(m)$ already suffices. This proves (A).

## A translation bound at each individual cut

For a list of signed digits conditioned to return, the [exponential moment bound (4)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-of-a-return-and-its-linear-forms) gives

~~~math
          \mathbb E\left|\sum_j a_j\xi_j\right|^2
                             \le\sum_j |a_j|^2 .                      \tag{8}
~~~

Indeed for real coefficients differentiate at zero, then sum the estimates for real and imaginary parts. This applies directly to a missing site by removing it from the list before conditioning.

Suppose $\beta$ is a nontorsion unit of log measure $H$ and degree $d$ reducing to $y$, with

~~~math
                  nH+d\ln(4\ell)<\ln p .                             \tag{9}
~~~

All relations at $y$ of degree at most $n$ and coefficient sum in absolute value at most $4\ell$ then hold at $\beta$. Indeed a nonzero algebraic integer evaluation would have log absolute norm below $\ln p$ despite reducing to zero.

Write $\xi_j=U_j-V_j$ for the signed return digits. At phase $s$ with incoming zero, represent $x$ by the lifted state just after the omitted digit. It is well defined by (9) using the prefix, and the zero final state gives the representation

~~~math
               x=-\sum_{j=1}^{n-s}\beta^{-j}\xi_{s+j}
~~~

in the order. Two such states differing by one in the field differ by one on these lifts. Let $w=n-s$ and project $\mathbb R^{w+1}$ orthogonally by $\Pi$ onto the complement of all polynomial multiples of the minimal polynomial of $\beta^{-1}$ fitting on sites $0,\ldots,w$. Then

~~~math
              u=\Pi e_0,\qquad \|u\|^2\ge 1-e^{-2H}.                 \tag{10}
~~~

For $w\lt d$ the projection is the identity. Otherwise only the first of the $w+1-d$ shifts of the minimal polynomial uses coordinate zero, with unit coefficient. The squared projection of $e_0$ onto their span equals the reciprocal squared norm of the first shift after projecting off all the others. This residual is the minimal polynomial times a real polynomial of constant coefficient one. By Jensen and Parseval its norm is at least $e^H$.

For the signed suffix coefficient vector $a=(0,-\xi_{s+1},\ldots,-\xi_n)$ put $`f(x)=\langle a,u/\|u\|\rangle`$. All representations of the same state give the same value since the difference is a multiple of the minimal polynomial. The second moment of $f$ under $m_s$ is at most one by (8), and when both states have positive mass,

~~~math
                       f(x+1)-f(x)=\|u\| .
~~~

In general if a real observable has second moment at most one on a probability $\nu$ and increases by $z>0$ on each matching edge with a given displacement, its translation loss is $\gg\min(1,z)$. Indeed the common mass transported on matching edges gives a coupling of that much of the real law and its translate by $z$. Hence the total variation between these two real laws is bounded by the original loss. A translation by $\lceil5/z\rceil z$ has total variation at least $1/2$ by testing $[-2,2]$ and the second moment. Use the triangle inequality. This proves at every cut

~~~math
                  1-L_{m_s}(1)\gg \sqrt{1-e^{-2H}}.                 \tag{11}
~~~

Also, if $|\sigma\beta|=e^r>1$, then $\mathbb E_{m_s}|\sigma x|^2\le1/(e^{2r}-1)$ by the suffix representation and (8). For $0\le i\le n$ the lifted displacement by $y^i$ is $\beta^i$ by (9). Project the complex coordinate onto the direction of $(\sigma\beta)^i$ and normalize its second moment as above. We obtain

~~~math
         1-L_{m_s}(y^i)\gg \min(1,e^{ir}\sqrt{e^{2r}-1}).              \tag{12}
~~~

Here $i$ in the real exponential is the integer index.

### An estimate independent of the lift

Assume $y$ has order at least $n$. If $h\ge c_0/\ln n$ for a sufficiently small absolute $c_0$, (3) follows from $D_y(1)\gg h$. Otherwise use the [greatest-rank minimizing lattice](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold) at threshold $\lambda=10^{-14}$. Its cost at width $n$ is at most $48\ell h$ by the [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), since the largest atom at width $n$ is at least the collision probability at width $\ell$. The minimizer at $\lfloor n/2\rfloor$ cannot be zero for sufficiently large $n$, since then the cost there would be $\lfloor n/2\rfloor\lambda$ and is also bounded above by $48\ell h$.

The common divisor argument at the first link gives a nontorsion unit reducing to $y$ of log measure $H\lt \lambda$. Its degree $d$ is at most the codimension of the minimizer at width $n$, hence $d\le48\ell h/\lambda$ by nonnegativity of integral log covolumes. Choosing $c_0$ sufficiently small in terms of $\lambda$ proves (9). Thus (11) yields $D_y(1)\gg\sqrt{H_{n-1}}$. This proves (3), using the [degree lower bound in the comparison at every bit length](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) for its second inequality.

## Combining the two estimates

Fix $\beta$ of sufficiently small positive log measure, and take $p$ large enough in terms of this unit. Then (9) holds, $y$ has order at least $n$ by the same test on the binomials, and

~~~math
                  h\le H+H^2
~~~

by the [embedding box count](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length). The unit is [reciprocal](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width), so the zero readings, which lift by (9), are closed under reversal. By (2), (11) and (12),

~~~math
   J_y(m)+D_y(m)\gg
       \max\left\{\frac{e^{-m(H+H^2)}}{1+m(H+H^2)},
               \ \sqrt H,\ \min(1,e^{r\min(m-1,n)}\sqrt r)\right\}.   \tag{13}
~~~

If $mH\ge(\ln m)/4$, the second term gives (4). Otherwise the first term is $\gg m^{-1/3}/(1+\ln m)$, which also suffices.

For (5) set $L=\ln m$ and consider large $m$. The bounded range follows from (1) and $h\le\ln2$. Increase the prime threshold so that $e^{rn}\sqrt r\ge1$. This covers $m>n$. For $m\le n$ put $v=\eta(L-3\ln L)$. If $mH\le v$ then $mH^2=o(1)$ uniformly, and the first term in (13) is at least a constant times $e^{-v}/L=m^{-\eta}L^{3\eta-1}$. Otherwise the third term gives at least a constant depending on $\alpha$ times

~~~math
         \min(1,\sqrt{L/m}\,e^{\alpha v})
                =m^{-\eta}L^{3\eta-1}
~~~

for large $m$. This proves (5).

The [sharper interior entropy estimate](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md#what-has-to-be-estimated) feeds into the same resampling argument and supplies the additional factor $\sqrt{\ln m}$ in (A). The leading constant in the square root test remains to be controlled. The dependence of the prime threshold on $\beta$ in (4) is important. The proof of (3) gives a lift in the small-rate range, but that lift can vary with the prime. It does not give the upper estimate $h\le H+H^2$ for such moving units.
