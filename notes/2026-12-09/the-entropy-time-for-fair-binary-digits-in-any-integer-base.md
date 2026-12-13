# The entropy time for fair binary digits in any integer base

Fix an integer $a\ge2$ and let $\mu_{N,q}$ be the law of $\sum_{j=0}^{N-1} B_j a^j$ modulo $q$, where the $B_j$ are independent fair bits. For each fixed $\delta>0$, at $N=\lceil(1+\delta)\log_2 q\rceil$ its total variation distance to uniform is at most $\exp(-c\sqrt{\ln X})$ for all but $O_{a,\delta}(X\exp(-c\sqrt{\ln X}))$ integers $X\le q<2X$ coprime to $a$. At $N=\lfloor(1-\delta)\log_2 q\rfloor$ the support has size at most $2^N$, giving distance at least $1-q^{-\delta}$ for $0<\delta<1$. Thus the mixing time divided by $\log_2 q$ tends to one in density among the coprime moduli. These are the digit law and the moduli in Eberhard and Varjú's Open Problem 8.1. Their Theorem 1.1 gives the upper threshold under the stronger condition $\ln2>\tfrac12\ln a$, and they also discuss $a=4$. [Eberhard and Varjú, Section 8](https://arxiv.org/pdf/2003.08117#page=23)

For prime moduli the post-threshold total variation error is $O(p^{-c})$ outside $O(X^{1-c})$ primes per dyad. All constants here may depend on $a,\delta$. The walk $X_{j+1}=aX_j+B_j$ started at zero has this endpoint law by reversal of the independent bits. Starting elsewhere translates it by a constant.

## Counting primitive frequencies with few nonzero integer carries

Fix $C=(1+\delta)/\ln2$. For a dyadic interval $R\le r<2R$ use the common width $N_R=\lfloor C\ln R\rfloor$. We show that outside $O(R^{1-\sigma})$ exceptional denominators, for some constants $\sigma,b>0$,
```math
     \sum_{\substack{1\le k\lt r\\(k,r)=1}}
       |\widehat\mu_{N_R}(k/r)|^2\ll R^{-b}.                              \tag{1}
```
Here $\widehat\mu_N(t)$ is the Fourier transform on the integer line, with magnitude $\prod_{j<N}|\cos(\pi a^j t)|$. This magnitude decreases with $N$ at each fixed $t$.

Set $\eta=1/(2(a+1))$. Let $u_j$ be the centered representative of $a^j k/r$ modulo one and $c_j=a u_j-u_{j+1}\in\mathbb Z$. Every carry has absolute value at most $(a+1)/2$. If both adjacent phases have magnitude at most $\eta$ then $c_j=0$. If at most $\rho N_R$ phases exceed $\eta$, at most $2\rho N_R$ carries are nonzero. The count of their possible words is at most $\exp(h_a(\rho)N_R)$ for large $R$, with $h_a(\rho)\to0$ as $\rho\to0$, by choosing the positions and their nonzero values.

For a fixed carry word, $a^{N_R-1}u_0$ is a fixed integer plus $u_{N_R-1}$. It follows that the possible $u_0$ lie in a single interval of length $a^{-(N_R-1)}$. Two distinct reduced fractions of denominators in $[R,2R)$ have distance at least $1/(4R^2)$ in centered coordinates. Thus each word accounts for $O(1+R^2a^{-N_R})$ primitive records $(r,k)$. Since $C\ln a>1$, choosing $\rho$ sufficiently small bounds the total number of these records by $O(R^{1-\sigma_0})$ for some $\sigma_0>0$. At every other denominator every primitive mode has
```math
                    |\widehat\mu_{N_R}(k/r)|
                  \le \cos(\pi\eta)^{\rho N_R}\le R^{-v}                  \tag{2}
```
for a fixed $v>0$ and all large $R$.

## A moment of order strictly below two

Choose a rational $f=t/l$ with $1/(C\ln2)<f<1$. On the $N_R$ digit sites take $l$ masks $I$, one for each cyclic starting class of $t$ consecutive residue classes modulo $l$. Each site belongs to $t$ masks and $|I|=fN_R+O(l)$. Let $\nu_I$ be the integer law of the sum restricted to a mask and let $u_{r,I}$ be its collision probability modulo $r$.

Each integer endpoint on a mask corresponds to a unique bit pattern, by uniqueness of base-$`a`$ expansion. Hence the integer collision probability is $2^{-|I|}$. For any two unequal native endpoints their difference $D$ is a nonzero integer of absolute value less than $a^{N_R}=R^{O_{a,C}(1)}$. At most $R^{o(1)}$ denominators in the dyad can divide $D$, by the divisor bound. For completeness, for each $\epsilon>0$ one has $d(m)\ll_\epsilon m^\epsilon$: for primes $\ell$ above a fixed cutoff, $e+1\le2^e\le\ell^{\epsilon e}$, and for each of the finitely many smaller primes take the finite supremum of $(e+1)/\ell^{\epsilon e}$. Averaging over two mask inputs gives
```math
                      \sum_{R\le r<2R}(u_{r,I}-2^{-|I|})
                                     \le R^{o(1)}.
```
Choose $0<\kappa<(2-2f)v$. Outside $O(R^{1-\kappa/2})$ denominators each excess is at most $R^{-1+\kappa}$, simultaneously for all the fixed masks. Since $C f\ln2>1$, Parseval gives $\sum_{k=0}^{r-1}|\widehat\nu_I(k/r)|^2=r u_{r,I}\ll R^\kappa$. On the primitive frequencies, independence and Hölder give
```math
     \sum_{(k,r)=1} |\widehat\mu_{N_R}(k/r)|^{2f}
       =\sum_{(k,r)=1}\prod_I |\widehat\nu_I(k/r)|^{2/l}
       \le\prod_I\left(\sum_{k=0}^{r-1}|\widehat\nu_I(k/r)|^2\right)^{1/l}
       \ll R^\kappa ,
```
where each sum over $k$ uses a complete residue system. Combining with (2) proves (1). Decreasing $\sigma$ if necessary, the union $E$ of the exceptional denominator sets satisfies $|E\cap[R,2R)|\ll R^{1-\sigma}$ in every dyadic interval. At prime moduli all nonzero frequencies are primitive, so (1) and Parseval prove the stronger prime assertion.

## Summing over the denominators of the characters of a composite cycle

Take $X\le q<2X$, $(q,a)=1$, and $N=\lceil C\ln q\rceil$. In the nontrivial squared Fourier mass, each reduced fraction $k/r$ appears exactly once when $r\mid q$, $r>1$, and $(k,r)=1$. For $r$ in its own dyad we have $N\ge N_R$. Thus good denominators $r\notin E$ have primitive mass $O(r^{-b})$ at this width.

Take $T=\exp(t_0\sqrt{\ln X})$ with a sufficiently small fixed $t_0>0$. The proportion among all dyadic integers of those divisible by some bad $r>T$ is at most $O(\sum_{r\in E,\ r>T}1/r)=O(T^{-\sigma})$. Here the number of integers divisible by $r\le2X$ in the dyad is at most $3X/r$. The average over the dyad of $\sum_{r\mid q,\ r>T,\ r\notin E}r^{-b}$ is $O(\sum_{r>T} r^{-1-b})=O(T^{-b})$. Therefore all but $O(X T^{-b/2})$ dyadic moduli have total contribution $O(T^{-b/2})$ from these good large divisors.

Every $r\mid q$ is coprime to $a$. In each interval of $1+\lceil\log_a r\rceil$ consecutive sites, every primitive frequency $k/r$ has a phase of absolute value greater than $\eta$. Otherwise all the intervening carries vanish and the last centered magnitude is $a^{\lceil\log_a r\rceil}$ times the first, which is at least $1/r$. This contradicts the bound $\eta$ at the final site. The resulting Fourier magnitude is at most $\exp(-c_a\lfloor N/(1+\lceil\log_a r\rceil)\rfloor)$. Hence all $2\le r\le T$, even counting divisors that do not divide $q$ but are coprime to $a$, contribute at most $O(T^2\exp(-c_a' N/\ln(2T)))$ to the summed squared mass. For small $t_0$ this is at most $\exp(-c''\sqrt{\ln X})$.

Combining the three estimates bounds the nontrivial squared Fourier mass by $\exp(-c'''\sqrt{\ln X})$ with the asserted exceptional count. Parseval and Cauchy–Schwarz bound total variation by half the square root of that mass. Since the coprime moduli have fixed positive density and $\delta$ was arbitrary, this yields the mixing-time assertion.
