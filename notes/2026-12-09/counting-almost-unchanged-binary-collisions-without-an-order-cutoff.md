# Counting almost unchanged binary collisions without an order cutoff

Let \(p\) range over the primes of \(X<p<2X\), with \(X=2^{n-1}\), and put \(m=\lfloor(n-2\log_2 n)/2\rfloor\). For every nonzero \(y\in\mathbb F_p\), write \(c_j(y)\) for the probability that two independent fair binary sums on \(1,y,\ldots,y^{j-1}\) are equal. Define a count over the whole field
\[
        N_m(p,\eta)=\#\{y\ne0:c_{m+1}(y)>(1-\eta)c_m(y)\}.
\]
It uses only the two consecutive collision counts at the prescribed length. Let \(L(m)\ge1\) be any prescribed function with \(\ln L(m)=o(\ln m)\). Then
\[
 \text{Lehmer's conjecture}\quad\Longleftrightarrow\quad
 \text{for some }\eta>0,\quad N_m(p,\eta)\le m/L(m)
       \text{ on a density-one set of primes}.                         \tag{1}
\]
The right side also suffices with the larger budget \(Km\) for any fixed \(K>0\). At **every** fixed \(0<a<1\) and \(\eta>0\), the proportion in each dyadic shell with \(N_m(p,\eta)>m^a\) has lower limit at least \(1-a\). Thus a fixed power saving in the whole-field count would be false independently of the conjecture.

At the original width \(m=n\) the same assertions hold for the count restricted by the single prefix measurement \(c_n(y)\ge p^{-1/3}\). A third version uses \(m=\lfloor n^{1/3}\rfloor\) and only the comparison of the two consecutive counts. In that version, on a density-one set of primes at most two punctured Perron readings per multiplier suffice to recover the two counts. [Native ratio, weighted two-word estimate and replication](a-single-terminal-collision-ratio-at-each-prime.md) · [Eigenvalue precision for the short version](reading-all-short-fair-collision-profiles-from-two-punctured-eigenvalues.md#a-one-step-estimate-from-all-expanding-conjugates)

## Which multipliers contribute under a gap

Write \(\varphi\) for Euler's totient function and put
\[
                   T_m(p)=\sum_{\substack{q\mid p-1\\\varphi(q)\le m}}
                                  \varphi(q).
\]
If Lehmer holds, there is a fixed \(\eta>0\) such that in each of the three versions
\[
                        N_m(p,\eta)=T_m(p)                              \tag{2}
\]
on a density-one set of primes. For the full-width version \(N_n\) here includes its stated prefix test.

First consider the marks with \(\varphi(\operatorname{ord}_p y)>m\). This condition excludes every cyclotomic factor of a signed word of degree at most \(m\) at the marked root. Indeed \(\deg\Phi_t=\varphi(t)\le m\) implies \(t\le2m^2<p\), and in characteristic \(p\) all roots of \(\Phi_t\) have order exactly \(t\). The upper-bound proofs in the terminal-ratio theorem use the order screen only for this exclusion. Under a gap take \(1-\eta\) strictly above the native supremum. Its two-word estimate excludes all these marks at half width on a density-one set of primes. It does the same at full width with the prefix test. At the shorter cube-root width the norm comparison excludes them at every sufficiently large prime. [Upper bounds at the three widths](a-single-terminal-collision-ratio-at-each-prime.md#a-two-word-estimate-moves-the-test-to-half-the-binary-width)

At the remaining orders, \(q\le C m\ln(2m)\). Indeed \(q/\varphi(q)\le1+\log_2 q\), since the product of the factors \(\ell/(\ell-1)\) for the distinct prime divisors is at most \(\prod_{i=1}^{\omega(q)}(1+1/i)=1+\omega(q)\); combine with \(q\le2m^2\). At a proportion \(1-o(1)\) of dyadic primes, \(p-1\) has no divisor between \(m/(\ln m)^2\) and \(C m\ln(2m)\). This is Ford's divisor-interval bound for shifted primes, since the logarithm of the quotient of the interval endpoints is \(o(\ln m)\). A derivation using normalized prime divisors is given below. [Ford, Theorems 1 and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

For any \(y\) of order \(q\), the terminal site \(y^m\) has at least \(b=\lfloor m/q\rfloor\) identical predecessors. For \(b\ge1\) put \(K_b(k)=4^{-b}\binom{2b}{b+k}\) for \(|k|\le b\), and zero elsewhere. On the integers
\[
      K_b(k-1)+K_b(k+1)\ \ge\ \frac{2b}{b+1}K_b(k).
\]
On the support, the sum of the two adjacent ratios equals
\((b+k)/(b-k+1)+(b-k)/(b+k+1)\), minimized at \(k=0\). Periodize along the site direction and convolve with the probability law of all the other difference digits. At the origin the resulting symmetric probability has the two adjacent values equal. Adding the terminal bit gives
\[
        \frac{c_{m+1}(y)}{c_m(y)}\ge 1-\frac{1}{2(b+1)}.                \tag{3}
\]
Also the support has at most \((2+m/q)^q\) possible sums, by grouping the sites of each residue class modulo \(q\). At \(q\le m/(\ln m)^2\), (3) tends to one uniformly and \(c_m(y)\ge e^{-o(m)}\). All these orders therefore pass both the required ratio and, when used, the full-width prefix test. This proves (2). Independently of Lehmer it proves \(N_m(p,\eta)\ge T_m(p)\) with probability tending to one, for every fixed \(\eta>0\).

For any prescribed \(L\) in (1), the same divisor-interval estimate excludes \([Y,Cm\ln(2m)]\) with probability tending to one for \(Y=m/(L(m)^2(\ln m)^2)\). Below \(Y\), Brun–Titchmarsh gives
\[
 \mathbb E_{X<p<2X}\sum_{\substack{q\mid p-1\\q\le Y}}\varphi(q)
   \ll Y,
\]
since the probability of \(q\mid p-1\) is \(O(1/\varphi(q))\) uniformly for \(q\le Cm\ln(2m)\). Thus \(T_m=o(m/L(m))\) in probability. Applied to (2), this proves the forward implication of (1). Conversely, under failure of Lehmer, for every fixed \(\eta,K>0\) the terminal-ratio replication theorem produces more than \(Km\) qualifying multipliers of order \(>\sqrt p\) on a fixed positive fraction of every sufficiently large dyadic shell. These multipliers are included in the whole-field count. This proves (1).

## The size of the contribution from small orders

There is a limit law for \(T_m\). Let \(\Pi\) be the Poisson point process on \((0,1]\) with intensity \(dt/t\). Its points have finite sum almost surely. Let \(\mathcal S\) be the compact set of all subsums of those points, including infinite convergent subsums, and define
\[
                     Z=\max(\mathcal S\cap[0,1]).
\]
For any \(m=m(n)\to\infty\) with \(m=O(n)\), a uniform prime of the dyadic shell satisfies
\[
               \frac{\ln(1+T_m(p))}{\ln m}\ \Longrightarrow\ Z.         \tag{4}
\]
The variable \(Z\) has no atoms and \(0<Z<1\) almost surely. Its largest single Poisson point is uniform on \((0,1)\), so \(\Pr(Z>a)\ge1-a\). Together with the unconditional lower comparison above this gives the claimed lower proportion for \(N_m>m^a\). Under a Mahler gap, (2) transfers the full limit law to the measured count for the indicated \(\eta\). Conversely if the measured count has the law (4) in the limit for any fixed \(\eta>0\), the replication conclusion rules out failure of Lehmer: a positive proportion with \(N_m>m\) in all large shells contradicts convergence to a variable strictly below one. This last conclusion follows by applying the closed-set bound for weak convergence to \([1,\infty)\).

Here are details of (4). For a prime divisor \(\ell\) of \(p-1\), its normalized logarithm is \(t_\ell=\ln\ell/\ln m\). On each compact subinterval of \((0,1]\) the resulting point process converges to \(\Pi\). For disjoint intervals \((a_i,b_i]\), the joint factorial moments of the counts of distinct primes there are sums over distinct tuples \(\ell_1,\ldots,\ell_k\). For fixed \(k\), the product of the primes is at most \(m^k=O_k((\ln X)^k)\). Siegel–Walfisz on the dyad gives the density \(1/\varphi(\prod\ell_j)\) with an error smaller than any fixed inverse power of \(\ln X\), uniformly in these moduli. Thus the moments factor in the limit, since \(\sum_{m^a<\ell\le m^b}1/(\ell-1)\to\ln(b/a)\) and repeated-prime diagonal contributions tend to zero. These are the moments of the independent Poisson counts. The result also follows from Ford's Poisson approximation for prime divisors of shifted primes. [Ford's shifted-prime model](https://arxiv.org/abs/2408.03803)

Include \(\min(v_\ell(p-1),\lfloor\ln m/\ln\ell\rfloor)\) copies of each \(t_\ell\) for \(\ell\le m\). Repetitions for \(\ell>m^\epsilon\) have probability \(o(1)\) at fixed \(\epsilon>0\), by Brun–Titchmarsh at the prime squares. For \(\ell\le m^\epsilon\), the expected total normalized log of the retained copies is at most
\[
     \frac{C}{\ln m}\sum_{\ell\le m^\epsilon}
        \sum_{\substack{k\ge1\\\ell^k\le m}}
                \frac{\ln\ell}{\varphi(\ell^k)}
          \ll \epsilon+1/\ln m .
\]
Truncating these small points moves their compact subsum set by at most their total mass in Hausdorff distance. The mean omitted mass of \(\Pi\) is \(\epsilon\) as well. Convergence of the finite truncated multisets therefore gives convergence of the full compact subsum sets, by first fixing \(\epsilon\) and then taking it to zero. The subsums at most one in the prime process correspond exactly to divisors of \(p-1\) at most \(m\).

For completeness, order the limiting points \(U_1>U_2>\cdots\). Their negative logs are the arrival times of a rate-one Poisson process, so \(U_j=e^{-j+o(j)}\) almost surely and the tail sum has that same exponential rate. The compact set \(\mathcal S\) has Lebesgue measure zero, since it is covered by \(2^j\) intervals of that tail length. Also \(U_1\) is uniform and independent of the subsequent points rescaled by \(U_1\), which have the original Poisson law. Thus \(\mathcal S=U_1(\mathcal S'\cup(1+\mathcal S'))\) where \(\mathcal S'\) has the law of \(\mathcal S\) and is independent of \(U_1\). For any fixed \(x>0\), \(x/U_1\) has a density and the set tested for membership has Lebesgue measure zero. Hence \(\Pr(x\in\mathcal S)=0\). In particular taking the maximum subsum below one is an almost surely continuous operation; its value is positive and has no atoms.

With probability tending to one there are no divisors in \([m/(\ln m)^2,Cm\ln(2m)]\), as used above. This also follows directly from this convergence. Prime factors in \((m,Cm\ln(2m)]\) occur with probability \(o(1)\) by Brun–Titchmarsh and the sum of prime reciprocals. Extending the truncation on prime powers from \(m\) to \(Cm\ln(2m)\) does not change the compact-set limit by the same small-mass estimate and large-square bound. A divisor in the displayed interval would put a normalized subsum at distance \(o(1)\) from one, which has zero limiting probability. The identical argument works for \(Y\) in the previous section.

Finally the number of divisors of \(p-1\) through \(Cm\ln(2m)\) is \(m^{o(1)}\) in probability, since its dyadic expectation is \(O((\ln m)^2)\) by the bound \(q/\varphi(q)\le1+\log_2 q\). Uniformly in that range \(\ln q-\ln\varphi(q)=O(\ln\ln m)\). The log of the sum defining \(T_m\) therefore differs from the log of the largest divisor at most \(m\) by \(o(\ln m)\) in probability. This proves (4).

## The distribution function and explicit prime proportions

Write \(F(a)=\Pr(Z\le a)\) and let \(\gamma\) denote Euler's constant. On the first half of the interval the distribution function is exactly linear:
\[
                  F(a)=e^{-\gamma}a,\qquad 0\le a\le\tfrac12.           \tag{5}
\]
To see this, let \(Y\) be the sum of all the points of \(\Pi\). If \(Y>a\) and one point exceeds \(a\), that point is already a subsum in \((a,1]\). If all points are at most \(a\), add them in decreasing order until their sum first exceeds \(a\). The finite partial sum is at most \(2a\le1\). Hence \(\{Z\le a\}=\{Y\le a\}\) in this range. With \(U\) the largest point, the Poisson scaling above gives \(Y=U(1+Y')\) with an independent copy \(Y'\). As \(U\) is uniform, \(\Pr(Y\le a)=a\,\mathbb E[(1+Y)^{-1}]\) for \(0\le a\le1\).

For the value of this expectation, the Poisson Laplace functional gives \(L(s)=\mathbb E e^{-sY}=\exp(\int_0^s(e^{-v}-1)\,dv/v)\). Differentiating gives \((sL(s))'=e^{-s}L(s)\). Integrating from zero to infinity gives
\[
          \mathbb E(1+Y)^{-1}=\int_0^\infty e^{-s}L(s)\,ds
               =\lim_{s\to\infty}sL(s)=e^{-\gamma}.
\]
The last equality uses \(\int_0^s(1-e^{-v})\,dv/v=\ln s+\gamma+\int_s^\infty e^{-v}\,dv/v\). [NIST DLMF, exponential integral identity 6.2.4](https://dlmf.nist.gov/6.2.E4)

There is also an exact gap formula at every exponent. Let \(\mathcal D=\mathcal S'\cup(1+\mathcal S')\), using the independent rescaled subsum set above. Sum over the open components \((l,r)\) of \((1,\infty)\setminus\mathcal D\), with \(1/r=0\) for the unbounded component. Then
\[
        F(a)=\mathbb E\sum_{(l,r)}
                 \left(\frac{a}{l}-\frac1r\right)_+,\qquad 0\le a\le1.   \tag{6}
\]
Indeed \(t=1/U\) has density \(dt/t^2\) for \(t\ge1\), independently of \(\mathcal D\). The point \(1\) belongs to \(\mathcal D\), which has Lebesgue measure zero. Conditional on \(\mathcal D\), almost every \(t>1\) lies in one of the displayed components and the largest element of \(\mathcal D\) at most \(t\) is \(l\). Thus \(Z=l/t\) there. Integration over the part with \(t\ge l/a\) gives the corresponding summand for \(a>0\). The identity at zero follows directly.

Each summand in (6) is convex in \(a\), so \(F\) is convex. Its chord from \(a=1/2\) to \(a=1\), together with (5), gives the unconditional quantitative lower bound for every fixed \(\eta>0\), \(K>0\) and all three measured counts above:
\[
 \liminf_{X\to\infty}\Pr_{X<p<2X}\{N_m(p,\eta)>K m^a\}
 \ \ge\ 1-F(a)\ \ge\
 \begin{cases}
  1-e^{-\gamma}a,&0<a\le 1/2,\\
  (2-e^{-\gamma})(1-a),&1/2\le a<1.
 \end{cases}                                                           \tag{7}
\]
The factor \(K\) changes the normalized logarithmic threshold by \(o(1)\), and \(F\) has no atoms. Under Lehmer's conjecture and for the fixed \(\eta\) of (2), the limit exists and equals \(1-F(a)\) for every \(0<a<1\). In particular the limiting fraction with more than \(K\sqrt m\) qualifying multipliers is \(1-e^{-\gamma}/2=0.71927\ldots\).


## The prime fraction when the budget approaches linear size

Let
\[
 \delta_0=1-\frac{1+\ln\ln 2}{\ln2}=0.08607\ldots,\qquad
 G(u)=u^{\delta_0}\{\ln(2/u)\}^{-3/2},\quad 0<u\le1.
\]
For \(1/2\le a<1\) the limiting tail satisfies
\[
                         1-F(a)\asymp G((1-a)/a) .                     \tag{A}
\]
The implied constants are absolute. More generally there are matching bounds on the actual dyadic count at many moving thresholds. Fix \(\eta>0\). There is \(0<c_\eta<1\) such that, for every \(L=L(m)\ge2/c_\eta\) with \(\ln L=o(\ln m)\), at all three widths the unconditional prime fraction satisfies
\[
 \Pr_{X<p<2X}\{N_m(p,\eta)>m/L\}\gg
 G\!\left(\frac{\ln(c_\eta L)}{\ln(m/L)}\right).                       \tag{B}
\]
In particular, for a sufficiently small *fixed* constant \(c>0\), a whole subgroup of more than \(cm\) qualifying multipliers occurs on at least
\((\ln m)^{-\delta_0}(\ln\ln m)^{-3/2}\) times a positive constant of the dyadic primes. Under a Mahler gap take the fixed \(\eta\) of (2). For each fixed \(\epsilon>0\) the sharp order is
\[
 \Pr_{X<p<2X}\{N_m(p,\eta)>m/L\}
       \asymp_{\eta,\epsilon}G\!\left(\frac{\ln L}{\ln m}\right)
 \quad\text{if}\quad L\ge(\ln m)^\epsilon,\qquad \ln L=o(\ln m).       \tag{C}
\]

For the lower bound, a divisor \(q\mid p-1\) supplies the entire subgroup of order \(q\). Every one of its \(q\) elements has order at most \(q\), and hence at least \(\lfloor m/q\rfloor\) repetitions of the terminal site. Choose \(c_\eta\) with \(1/[2(\lfloor1/c_\eta\rfloor+1)]<\eta\) and \(c_\eta\ln(2+1/c_\eta)<(\ln2)/3\). At \(q\le c_\eta m\), (3) ensures every group element passes the ratio test. Its collision probability is at least \((2+m/q)^{-q}\), since the bound on the support is increasing in the order. At \(m=n\) this is greater than \(p^{-1/3}\) for all sufficiently large \(p\). Thus one divisor of \(p-1\) in \((m/L,c_\eta m]\) suffices for (B).

For \(2y\le z\le y^2\) with \(y\to\infty\) and \(z=O(m\ln(2m))\), the dyadic prime fraction with some divisor of \(p-1\) in \((y,z]\) is bounded above and below by absolute positive constants times \(G(\ln(z/y)/\ln y)\). Indeed Koukoulopoulos's Theorems 1.3 and 1.6 compare that dyadic shifted-prime count to \(H(x,y,z)/\ln x\), where \(H\) counts ordinary integers up to \(x\) having such a divisor. Take \(s=-1,\ x=2X-1,\ \Delta=X,\ B=2\); all the interval hypotheses hold for large \(X\). Ford's Theorem 1(v) gives \(H(x,y,z)/x\asymp G(\ln(z/y)/\ln y)\). Taking \(y=m/L,\ z=c_\eta m\) proves (B). For fixed \(1/2\le a<1\), take \(y=m^a,\ z=m\). The Poisson subsum convergence above gives limit \(1-F(a)\) for this divisor event, since neither boundary has positive hitting probability. Taking the dyad limit at fixed \(a\) proves (A) with the same absolute constants. [Koukoulopoulos, *Divisors of shifted primes*, Theorems 1.3 and 1.6](https://dms.umontreal.ca/~koukoulo/documents/publications/hxyzps.pdf) · [Ford, *The distribution of integers with a divisor in a given interval*, Theorem 1(v)](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

For the upper estimate in (C), set \(y=m/[L^2(\ln m)^2]\) and \(z=Cm\ln(2m)\) as in the proof of (2). If \(T_m>m/L\), either there is a divisor in \((y,z]\) or the contribution from orders at most \(y\) exceeds \(m/L\). The latter has probability \(O(1/[L(\ln m)^2])\) by the first-moment estimate. The former has probability \(O(G(\ln(z/y)/\ln y))\) by the preceding divisor bound. When \(L\ge(\ln m)^\epsilon\), both \(\ln(z/y)/\ln y\) and \(\ln(c_\eta L)/\ln(m/L)\) are within fixed positive factors of \((\ln L)/\ln m\). To pass from \(T_m\) to \(N_m\) one only needs the upper comparison. Under the gap the two-word estimate excludes marks of totient exceeding \(m\) outside a relative fraction \(O_\eta((\ln n)/n)\) at half width, \(O_\eta(n\ln n\,X^{-1/3})\) at full width with the prefix test, and zero at cube-root width for all large primes. These errors and the first-moment term are \(o(G((\ln L)/\ln m))\) in the stated range. This gives (C) without taking a fixed-exponent limit. [The two-word exception counts at each width](a-single-terminal-collision-ratio-at-each-prime.md#a-two-word-estimate-moves-the-test-to-half-the-binary-width)


## One fixed prime-density target

At the near-half width in (1), let \(D_X(\eta)\) be the fraction of primes \(X<p<2X\) for which \(N_m(p,\eta)>\sqrt m\). Write \(\gamma_{\rm E}\) for Euler's constant. There is a single numerical criterion:
\[
 \text{Lehmer's conjecture}\quad\Longleftrightarrow\quad
 \exists\,0<\eta<1/2:\quad
 \liminf_{X=2^{n-1}\to\infty}D_X(\eta)
       =1-\tfrac12e^{-\gamma_{\rm E}}=0.7192702582\ldots .             \tag{8}
\]
The unconditional lower bound is the right side for every fixed \(\eta>0\). A gap gives the actual limit by (2), (4) and the explicit distribution at \(a=1/2\).

For the converse and a quantitative bound, take finitely many nontorsion units \(\beta_i\), each with some fixed native ratio \(r_{u_i}(\beta_i)>1-\eta\), \(u_i\ge1\). Let \(\rho\) be the density of primes where at least one minimal polynomial has a root. This is the Chebotarev density of a fixed union of classes in one splitting field. For any fixed \(0<a<1\), with \(F(a)=\Pr(Z\le a)\),
\[
 \liminf_{n\to\infty}
      \Pr_{X<p<2X}\{N_m(p,\eta)>m^a\}
               \ \ge\ 1-(1-\rho)F(a).                                 \tag{9}
\]

First, conditional on any fixed Chebotarev union of positive density, the law in (4) is unchanged. In the factorial-moment proof for primes \(\ell>m^\epsilon\), the tuple moduli eventually avoid all divisors of the fixed field discriminant. The Chebotarev form of Bombieri–Vinogradov of Murty and Murty gives the required progression mean with relative error tending to zero after summing over these moduli: the moduli are polylogarithmic, there is a fixed positive level of distribution, and each modulus arises from at most \(k!\) ordered tuples at fixed moment order \(k\). For abelian fields the ordinary progression theorem with the fixed conductor suffices. The unconditional bounds for small prime factors, large squares and the divisor count survive division by the fixed positive Chebotarev density. Thus the truncation proof of (4) works under the conditioning. [Murty–Murty theorem in Thorner, Lemma 1](https://link.springer.com/article/10.1186/2197-9847-1-4)

Second, on all but a vanishing fraction of the root primes for a fixed \(\beta,u\) from the list, there are \(\gg_u m/\ln m\) distinct multipliers with the prescribed native ratio. Choose all primes \(k\) in \((m/(u+1),m/u]\). Their number is \(\asymp_u m/\ln m\) and for large \(m\) each \(T^k-\beta\) is irreducible over \(\mathbb Q(\beta)\). The proportion of dyadic primes at which even one such \(k\) divides \(p-1\) is \(O_u(1/\ln m)\) by Brun–Titchmarsh. Also, except at \(O_\beta(m^2)\) primes, every reduction \(z\) of \(\beta\) has order \(>m\), by the norms of \(\beta^i-1\) through \(i=m\). Thus each \(k\) supplies its unique \(k\)-th root of \(z\) and all are different. The signed-word norm sieve from the half-width proof removes \(3^{m+1}n^{O_{\beta,u}(1)}=o(X/\ln X)\) primes, so at every remaining root these ratios agree exactly with \(r_u(\beta)\). A finite union over the list retains these bounds. [Radical identity and norm sieve](a-single-terminal-collision-ratio-at-each-prime.md#a-two-word-estimate-moves-the-test-to-half-the-binary-width)

Consequently \(N_m>m^a\) on almost every prime of the root union. On its complement use \(N_m\ge T_m\) with probability tending to one and the conditional form of (4). This gives (9), including when the complement is empty. If Lehmer fails, the native ratio supremum is one, so for each proposed \(\eta\) a fixed unit supplies a ratio strictly above \(1-\eta\). The density \(\rho\) of its root primes is positive, which gives a strict excess in (9) at \(a=1/2\). This proves (8). The size of that excess may depend on \(\eta\) and the unit.

Attaining the baseline at a specified threshold gives a numerical gap. Indeed (9) then rules out a native ratio above \(1-\eta\) for every fixed nontorsion unit. For each such unit \(\beta\), its first \(j\) powers have at most \(C_\beta(1+j)^d M(\beta)^j\) binary sums by the embedding estimate. Cauchy–Schwarz and telescoping the collision ratios give \(\sup_u r_u(\beta)\ge M(\beta)^{-1}\). Hence equality in (8) at that \(\eta\) implies \(M(\beta)\ge(1-\eta)^{-1}\) for every nontorsion unit. More generally if the observed lower limit at this threshold is at most the baseline plus \(\epsilon>0\), every unit with \(M(\beta)<(1-\eta)^{-1}\) must have degree at least \(e^{-\gamma_{\rm E}}/(2\epsilon)\). Its root-prime density is at least the reciprocal of its degree by the orbit-counting formula for the transitive Galois action. [Native embedding bound](a-single-terminal-collision-ratio-at-each-prime.md)

For the actual threshold \(1-\eta=0.85\), Lehmer's degree-ten unit supplies a qualifying ratio since its reciprocal measure is \(0.8501371309\ldots\). Its root-prime density is \(63/160\). Indeed its Galois group on the ten roots acts on five reciprocal pairs by all permutations and by all sign changes of even parity. Among the 120 permutations the numbers with \(0,1,2,3,4,5\) fixed pairs are \(44,45,20,10,0,1\). Given \(k<5\) fixed pairs, the fraction of the 16 sign choices fixing at least one root is \(1-2^{-k}\); at the identity permutation every even sign choice fixes a root. This gives \(756/1920=63/160\). Hence, unconditionally,
\[
           \liminf_{n\to\infty}D_X(0.15)
             \ \ge\ 1-\frac{97}{320}e^{-\gamma_{\rm E}}
             =0.8298075940\ldots .                                    \tag{10}
\]
These are analytical density bounds; no computation of finite-prime frequencies is used in them. [Lalande, Galois group of Lehmer's polynomial](https://matwbn.icm.edu.pl/ksiazki/aa/aa88/aa8828.pdf#page=1)

The same fixed-density criterion holds at the simpler width \(m=\lfloor n/3\rfloor\). For the upper comparison, (3) in the terminal-ratio note and \(c_m\ge2^{-m}\) exclude at most \(O_\eta(4^m\ln n)=o(X/\ln X)\) primes under a gap. The norm exclusions in (9) remain negligible since \(3^m n^{O(1)}=o(X/\ln X)\). All small-order and conditional-limit arguments use only \(m\to\infty\), \(m=O(n)\).

The fixed-density criterion (8) also holds at **full width** \(m=n\) with the prefix condition \(c_n\ge p^{-1/3}\). At this width use in (9) any finite set of units satisfying \(M(\beta)<\min(2^{1/3},1/(1-\eta))\), with \(\rho\) their root-prime density. They yield the same lower bound, including (10) at \(\eta=0.15\). Moreover let \(J_n(p,\eta)\) count just the measured points of order \(>\sqrt p\) passing the prefix and ratio tests. Then
\[
     \lim_{b\downarrow0}\liminf_{n\to\infty}
       \Pr_{X<p<2X}(J_n(p,\eta)>bn)\ge\rho .
\]
In particular this lower bound is at least \(63/160\) at the \(0.85\) threshold even with both screens.

To verify the full-width assertion, fix one such unit. Choose \(\ln M(\beta)<h<(\ln2)/3\) and \(1-\eta<\tau'<1/M(\beta)\). The native support bound gives \(c_j(\beta)\ge e^{-jh}\) at every sufficiently large \(j\). Infinitely many \(u\) have \(r_u(\beta)>\tau'\), as an eventual opposite inequality would contradict the same native embedding bound with exponential rate arbitrarily close to \(\ln M(\beta)\). Fix one such large \(u\). The radical formula for the lanes gives \(c_n(\alpha)\ge e^{-hn}\) for every permitted \(k\) in \((n/(u+1),n/u]\). The one-word norm bound for these \(O(n)\) radical polynomials makes the excess after reduction at most \(2^{-n/3}\) simultaneously outside \(O_{\beta,u}(n\ln n\,2^{n/3})\) dyadic primes. Both measured inequalities therefore hold. Outside a further vanishing proportion, every reduction of the fixed unit has order above \(\sqrt p\) by the fixed-unit order estimate.

For any fixed tolerance \(\epsilon>0\), all but an \(\epsilon\) fraction of the dyadic primes have at least \(c_{\epsilon,\beta,u}n\) allowed \(k\) coprime to \(p-1\). Indeed first sieve out the primes at most a fixed \(V\) containing all forbidden binomial primes. Periodicity leaves a fraction \(\gg1/\ln(2V)\) of that interval. The additional loss divided by \(n\) is at most \(\sum_{V<\ell\le n,\ \ell\mid p-1}1/\ell\) over primes, of dyadic mean \(O(1/V)\) by Brun–Titchmarsh. Choose \(V\) large for the given tolerance and apply Markov. At each remaining root prime the distinct allowed radicals have the same large order as the seed. Taking finite unions and then \(\epsilon\downarrow0\) proves the linear-budget claim. Using the conditional small-order law on the complement gives (9) for the indicated fields at full width. Under a gap use (2), and under failure choose a unit of sufficiently small measure. This proves the full-width equivalence. [Fixed-unit order estimate](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees) · [Natural-width radical and norm comparison](a-single-terminal-collision-ratio-at-each-prime.md)

There is an exact formula for the excess at every fixed threshold when the width grows more slowly with the bit length of the prime. [Exact prime proportion and its Galois interpretation](the-exact-prime-proportion-for-a-short-binary-collision-test.md)

A uniform bound over every prime would fail even for the small orders alone. Put \(D_B=\operatorname{lcm}(1,\ldots,B)\), and take a prime \(p\equiv1\bmod D_B\) with \(p\ll D_B^C\) by Linnik's theorem. Since \(\ln D_B\sim B\), these primes have \(n\asymp B\) and are unbounded. Every order \(q\le B\) occurs. For \(q\le c_\eta m\) with \(c_\eta>0\) small, (3) ensures the required ratio, and \(q\ln(2+m/q)\) ensures the full-width prefix condition as well. Summing \(\varphi(q)\) through \(\min(B,c_\eta m)\) gives \(N_m(p,\eta)\gg_\eta m^2\) along this sequence at each stated width.

In fact a quadratic count occurs in **every sufficiently large dyadic shell**. Fix \(0<t<1/2\) and \(\eta>0\). At each of the stated widths there is \(c_{\eta,t}>0\) such that
\[
  \Pr_{X<p<2X}\{N_m(p,\eta)\ge c_{\eta,t}m^2\}
       \ \ge\ \exp[-(1+o(1))(c_\eta m)^t],                            \tag{D}
\]
where \(c_\eta\) is the constant chosen in the moving-budget proof. This yields \(X^{1-o(1)}\) primes per shell. Choosing the largest width \(n\) on the right also yields one family of primes for all the stated widths simultaneously.

Put \(B=\lfloor c_\eta m\rfloor,\ Y=B^t\), and \(D=\operatorname{lcm}(1,\ldots,\lfloor Y\rfloor)\). At \(p\equiv1\bmod D\) every divisor \(q\) of \(D\) in \((B/2,B]\) gives \(\varphi(q)\) distinct qualifying multipliers, by the proof of (B). Dickman's fixed-parameter theorem gives \((\rho(1/t)/2+o(1))B\) integers in that interval with all prime factors at most \(Y\), where \(\rho(1/t)>0\). Among them at most \(O(B/\sqrt Y)\) fail to divide \(D\). A failing integer has a prime-power divisor \(\ell^j>Y\), with \(\ell\le Y,\ j\ge2\). For each \(\ell\le\sqrt Y\) use its first power above \(Y\) to bound the number of multiples by \(B/Y\); for \(\ell>\sqrt Y\) sum \(B/\ell^2\). Also \(\sum_{q\le B}q/\varphi(q)\ll B\), by expanding \(q/\varphi(q)=\sum_{d\mid q}\mu^2(d)/\varphi(d)\) and using the convergent Euler product for \(\sum_d\mu^2(d)/(d\varphi(d))\). Consequently a positive fraction, depending only on \(t\), of the integers in \((B/2,B]\) divide \(D\) and have \(\varphi(q)\gg_t B\). Summing over their disjoint exact-order classes proves the quadratic bound at every prime in the progression. If \(D\) is constructed at width \(n\), it contains the corresponding lcm for each smaller width. [Hildebrand and Tenenbaum, fixed-parameter smooth-number estimate](https://tenenb.perso.math.cnrs.fr/PPP/Psi%2B.pdf#page=1)

For the frequency of that progression, \(\ln D\sim Y=o(\sqrt{\ln X})\) by the prime number theorem. The uniform prime number theorem in arithmetic progressions gives the dyadic sum of \(\ln p\) in this class with absolute error \(O(Xe^{-c\sqrt{\ln X}})\). Its main term is \(X/\varphi(D)\) when there is no exceptional zero. If a real zero \(\beta\) occurs, the exact dyadic main term at the class \(1\) is
\[
 \frac{1}{\varphi(D)}\int_X^{2X}(1-v^{\beta-1})\,dv
       \gg \frac{X}{\varphi(D)}
                    \min\{1,(1-\beta)\ln X\}.
\]
Siegel's bound \(1-\beta\gg_\epsilon D^{-\epsilon}\) holds for each fixed \(\epsilon>0\), also when the character's conductor is a proper divisor of \(D\). Thus the main term is \(\gg_\epsilon X D^{-1-\epsilon}\). The absolute error is \(o(XD^{-1-\epsilon})\) since \(\ln D=o(\sqrt{\ln X})\). Dividing by \(\ln(2X)\) and normalizing by the prime count in the dyad gives a fraction \(\gg_\epsilon D^{-1-\epsilon}\) for every fixed \(\epsilon>0\), which proves (D). The threshold implicit in (D) is ineffective. [Montgomery and Vaughan, Chapter 11, Corollaries 15 and 20, formulas (32) and (34)](https://personal.science.psu.edu/rcv4/568s20/568chapter11.pdf)

The order \(m^2\) is sharp for the contribution \(T_m\) from small totients. For every prime \(T_m\le m\,\#\{q:\varphi(q)\le m\}\ll m^2\). Indeed \(\sum_{q\le z}(q/\varphi(q))^2\ll z\) by the convergent product \(\prod_\ell(1+[(1-1/\ell)^{-2}-1]/\ell)\). For \(2^j m<q\le2^{j+1}m\) with \(j\ge0\), the condition \(\varphi(q)\le m\) forces \(q/\varphi(q)>2^j\), and the mean square bounds the number there by \(O(m2^{-j})\). The bound concerns \(T_m\); the contribution from large totients to the unrestricted count remains a separate question.

## Upper bound for the excess at full width

Let \(0<\eta\le1/20\) be fixed, \(m=n\), and retain the prefix condition \(c_n(y)\ge p^{-1/3}\) in \(N_n\). Outside a density-zero set of primes one has unconditionally
\[
       0\le N_n(p,\eta)-T_n(p)\le p^{\,A(\eta)+o(1)},\qquad
       A(\eta)=\frac{s\ln(1+s)}{2(1+s)\ln 2},\quad
       s=-2\ln(1-2\eta).                                               \tag{11}
\]
For example \(A(0.01)=0.0011096637\ldots\). This also bounds the original count of multipliers of order \(>\sqrt p\) with this prefix and ratio. In the limit of small fixed \(\eta\), \(A(\eta)\sim(8/\ln2)\eta^2\).

Indeed the marks with \(\varphi(\operatorname{ord}_p y)\le n\) contribute exactly \(T_n\) with probability tending to one, by (3) and the shifted-divisor interval estimate. All remaining marks have nontorsion factors in the single-word recovery argument. Outside \(O(X^{2/3}n\ln n)\) dyadic primes, the two-word charge supplies such a polynomial \(P\) at each qualifying mark with native ratio at least \(1-\eta-1/n\). Put \(s_n=-2\ln(1-2\eta-2/n)\). The exponential-tilt and rank estimates give
\[
           H(P)\le\tfrac12\ln(1+s_n),\qquad
           \deg P\le\frac{2n s_n}{1+s_n}.
\]
For fixed \(1<T<1.32471\ldots\), the theorem of Dubickas and Konyagin bounds the number of degree-\(d\) integral polynomials of nonzero constant term, positive leading coefficient and Mahler measure at most \(T\) by \(\exp[(1/2+o(1))d\ln T]\) as \(d\to\infty\). Here \(\sqrt{1+s_n}\) is bounded strictly below the plastic number in the stated range. Apply the theorem at any fixed \(T>\sqrt{1+s}\) sufficiently close to \(\sqrt{1+s}\), then let \(T\) decrease to that endpoint. To count all field roots, sum over degrees through \(2ns_n/(1+s_n)\) and multiply each polynomial count by its degree. The polynomial factors in \(n\) contribute \(o(n)\) to the log bound, and bounded degrees contribute finitely many polynomials. This yields (11). The desired \(O(n)\) upper for even one fixed positive \(\eta\) remains unproved. [Two-word recovery and the full catalogue](counting-the-native-factors-of-a-large-terminal-collision-ratio.md) · [Exponential tilt and rank estimates](what-near-invariance-of-one-binary-collision-forces-on-the-native-discriminant.md) · [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)


## A joint constraint from two consecutive blocks

Keep the full width and hypotheses of (11). Its upper exponent can be replaced by
\[
 B(\eta)=\frac{\ln^2(1+s)}{4\ln 2}\,
     \max_{w\ge0}\frac{w}{\ln^2(2\cosh w)},\qquad s=-2\ln(1-2\eta).
                                                                        \tag{12}
\]
In particular \(B(0.01)=0.00046887544\ldots\) and \(B(\eta)\sim4.78143\ldots\,\eta^2\) as \(\eta\downarrow0\). The prime count at each fixed positive threshold still has the \(o(1)\) in the exponent of (11).

Let \(P\) be one recovered unit polynomial with a root \(\beta\). Write \(A\) for multiplication by \(\beta\) on the realified conjugate space, \(v_i=A^iv_0\) for its power columns and \(G_j=\sum_{i<j,\ i\ge0}v_iv_i^*\). Here \(d=\deg P\le n\) and \(G_n\) is positive definite by Vandermonde independence. The exponential tilt applied to a real linear functional on all conjugates gives
\[
 \lambda_n=v_n^*G_n^{-1}v_n\le -2\ln(2r_n(P)-1)\le s_n .
\]
The corresponding \(\lambda_j\) decrease for \(j\ge n\). Indeed conjugating \(G_j\) by \(A^{-j}\) gives the increasing positive matrices \(\sum_{i=1}^j v_{-i}v_{-i}^*\), with terminal column \(v_0\). The determinant lemma bounds each ratio \(\det G_{j+1}/\det G_j=1+\lambda_j\), so
\[
  (1+s_n)^n\ge\frac{\det G_{2n}}{\det G_n}
    =\det(I+CC^*)\ge\prod_\sigma (1+|\sigma\beta|^{2n}),\qquad
  C=G_n^{-1/2} A^n G_n^{1/2}.                                        \tag{13}
\]
For the last inequality, put \(C\) in complex Schur triangular form. The determinant is the sum of the squared absolute values of all its minors, including the empty minor. The principal minors alone give the displayed product.

For each conjugate put \(t_\sigma=n\ln|\sigma\beta|\). The unit norm gives \(\sum t_\sigma=0\) and \(\sum|t_\sigma|=2nH\), where \(H=\ln M(P)\). In (13) use \(\ln(1+e^{2t})=t+\ln(2\cosh t)\). The second term is even and convex, giving the joint bound
\[
       \frac dn\ln\!\left(2\cosh\frac{2nH}{d}\right)\le\ln(1+s_n).
                                                                        \tag{14}
\]
Set \(w=2nH/d\). Inequality (14) bounds \(dH/n\) by \(\frac12\ln^2(1+s_n)\max_w w/\ln^2(2\cosh w)\). The unique positive maximizing \(w=0.74914355\ldots\) solves \(\ln(2\cosh w)=2w\tanh w\). The right side minus the left has strictly positive derivative for \(w>0\) and changes sign. The maximum equals \(0.82855852\ldots\).

To use the fixed-height counting theorem, partition the bounded range of \(H\) from (11) into intervals of a fixed mesh \(b>0\), all endpoints strictly below the log of the plastic number. For a nonempty bin with upper endpoint \(h\), apply the theorem at \(T=e^h\) to each occupied degree. If \(H\) belongs to that bin, \(dh\le dH+nb\). The bounds on \(dH\) are uniform and there are only finitely many bins. Summing the degrees and their possible roots costs \(e^{o(n)}\) at fixed mesh. Letting \(b\downarrow0\) after taking the dyadic upper limit proves (12).

The number of conjugates off the unit circle also enters (13) explicitly. If exactly \(k\) of the \(d\) conjugates are off the circle, the left side in (14) can be increased to
\[
    \frac{d-k}{n}\ln2+\frac{k}{n}\ln\!\left(2\cosh\frac{2nH}{k}\right).
\]
For Salem polynomials \(k=2\), and hence \((d-2)\ln2/n+2H\le\ln(1+s_n)\). Maximizing \(dH/n\) subject to this linear constraint and repeating the same height-bin argument bounds the contribution of **roots of recovered Salem polynomials** by
\[
                 p^{\,\ln^2(1+s)/(16(\ln2)^2)+o(1)} .                 \tag{15}
\]
This applies as well to recovered polynomials with \(k=o(n)\) uniformly across the collection.
