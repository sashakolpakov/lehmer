# The exponential rate of the largest binary collision in a prime cycle

Let \(2^{n-1}<p<2^n\). Write \(c_n(y)\) for the probability that two independent fair binary sums on \(1,y,\ldots,y^{n-1}\) agree modulo \(p\). Fix \(K\ge0\), discard the largest \(\lfloor Kn\rfloor\) probabilities among multipliers of order greater than \(2n^2\), and let \(M_{n,K}(p)\) be the largest remaining probability. For \(K=0\) this is the ordinary maximum. Set it to zero if the list is exhausted. Put
\[
 e_* = \inf_{\beta}\lim_{j\to\infty}-j^{-1}\ln c_j(\beta),
\]
over nontorsion algebraic units, with equality of binary sums in characteristic zero. For each \(0<t\le4\),
\[
       \lim_{n\to\infty} -\frac{1}{tn}\ln\mathbb E_p M_{n,K}(p)^t
                       =e_* .                                          \tag{1}
\]
The same identity holds when the order cutoff is \(\sqrt p\). In particular the series
\[
              G_K(z)=\sum_{n\ge1}z^n\mathbb E_p M_{n,K}(p)^2           \tag{2}
\]
has radius exactly \(e^{2e_*}\). These statistics use one collision probability per multiplier. There is no choice of a retention threshold or minimum collision probability.

The endpoint \(z=1\) admits derivatives of every order from inside the unit disk unconditionally. Lehmer's conjecture is equivalent to analytic continuation through this one point. A radius \(R>1\) would imply \(M(\beta)\ge\sqrt R\) for every nontorsion unit. The known upper bound on the radius is the square of Lehmer's degree-ten number. The conjectural strict inequality \(R>1\) remains open.

## Two independent binary differences

Requiring the differences in two consecutive blocks to vanish separately gives \(c_{i+j}(\beta)\ge c_i(\beta)c_j(\beta)\). Thus each native rate \(e(\beta)\) exists, equals the infimum of its finite-width rates, and \(c_n(\beta)\le e^{-ne_*}\) for every unit in this infimum. The embedding count gives \(e(\beta)\le\ln M(\beta)\). In the other direction the expanding-conjugate inequality bounds every one-step ratio by \((1+M(\beta)^{-1})/2\), so \(e_*>0\) is equivalent to a positive Mahler gap. In particular \(e_*\le\ln(1.17629)<(\ln2)/4\). [Native upper and lower bounds](a-single-terminal-collision-ratio-at-each-prime.md) · [Expanding Gram determinant](reading-all-short-fair-collision-profiles-from-two-punctured-eigenvalues.md#a-one-step-estimate-from-all-expanding-conjugates)

Here is a bound that treats the exceptional primes in the mean itself. Suppose \(b\ge2^{-n}\) bounds \(c_n(P)\) for all nontorsion monic irreducible unit factors of nonzero signed words through width \(n\). For a uniform dyadic prime,
\[
   \mathbb E_p\sum_{\substack{\varphi(\operatorname{ord}_p y)>n\\ c_n(y)>2b}}
                          c_n(y)^2
             \ll (1+n)^C2^{-n}                                        \tag{3}
\]
for an absolute constant \(C\).

Take independent fair difference polynomials \(W,V\) of width \(n\). At a mark in (3), \(W\) is nonzero and vanishes at \(y\) with probability \(c_n(y)-2^{-n}>c_n(y)/2\). After trimming its initial power and normalizing the leading sign, select a marked irreducible factor \(P\). Its leading and constant coefficients are units. A cyclotomic factor of degree at most \(n\) could only have index at most \(2n^2<p\), and its reductions retain that exact order. Thus \(P\) is nontorsion. Conditional on the chosen \(W,P\), the probability that \(V(y)=0\) and \(P\nmid V\) equals \(c_n(y)-c_n(P)>c_n(y)/2\).

For fixed tapes, sum such events over all marks and primes by charging \(\ln p\) to a nonzero norm at a root of a factor of \(W\). Each distinct residue root at the same prime gives a distinct maximal ideal of the monic polynomial order, so its contribution is paid by the determinant of multiplication by \(V\). For each factor the log norm is at most \((\deg P)\ln(n+1)+n\ln M(P)\). Their degrees sum to at most \(n\) and their log measures sum to at most \(\frac12\ln n\) by the circle \(L^2\) bound on \(W\). After division by \(\ln p\asymp n\) and by the number of dyadic primes, averaging over the tapes gives (3). This argument allows the maximizing mark to vary freely with the prime.

Use \(b=e^{-ne_*}\). For \(2\le t\le4\), a heavy maximum satisfies \(M_{n,K}^t\le\sum_{\rm heavy}c_n(y)^2\), since collision probabilities never exceed one. The order cutoff \(>2n^2\) implies the totient cutoff by \(q\le2\varphi(q)^2\). Hence
\[
     \mathbb E_p M_{n,K}^t\le (2e^{-ne_*})^t+O((1+n)^C2^{-n}).
\]
For \(0<t<2\) use the second moment and Jensen's inequality. Since \(4e_*<\ln2\), these are the upper bounds needed in (1).

For the reverse bound with \(K=0\), fix a unit \(\beta\) with rate within \(\epsilon\) of \(e_*\). Its root primes have fixed positive density. At all but a vanishing fraction every reduction has order \(>\sqrt p\), and reducing a native collision gives a field collision. Thus \(c_n(y)\ge c_n(\beta)\ge e^{-n(e_*+2\epsilon)}\) for all large \(n\) on these primes. For the cutoff \(2n^2\) the order assertion also follows directly by summing the log norms of \(\beta^j-1\) through \(2n^2\).

For the deletions, take a fixed \(u\) large enough that \(-j^{-1}\ln c_j(\beta)\le e(\beta)+\epsilon\) for \(j=u,u+1\). The fixed-unit splitting construction with strides \(n/(u+1)<k\le n/u\) supplies more than \(Kn\) distinct high-order radical reductions on a fixed positive fraction of every sufficiently large dyad. It uses a fixed auxiliary integer with arbitrarily many divisors, the binomial irreducibility criterion and a sieve for integers coprime to \(p-1\). It suffices here that the collision probabilities can only increase upon reduction. For an irreducible radical the lane identity \(c_n(\beta^{1/k})=c_u(\beta)^{k-v}c_{u+1}(\beta)^v\), \(v=n-ku\), gives the lower bound \(e^{-n(e(\beta)+\epsilon)}\) for every such mark. Taking the width limit before sending \(\epsilon\) to zero proves (1). [Fixed-unit splitting, orders and number of surviving roots](a-single-terminal-collision-ratio-at-each-prime.md#one-native-ratio-appears-at-more-than-any-fixed-multiple-of-the-width)

Finally, every factor used in (3) has degree at most \(n\). Dobrowolski's bound and the native one-step estimate allow \(b=\exp[-cn(\ln\ln n/\ln n)^3]\) there for all sufficiently large \(n\). Thus the coefficients of (2) are bounded by a constant times this stretched exponential, and multiplying them by any fixed power of \(n\) still gives a summable series. Formula (1) gives the radius by the root test. If \(e_*=0\), the coefficients are nonnegative and Pringsheim's theorem makes \(1\) a singularity. If \(e_*>0\), (2) converges on a larger disk. This proves the analytic criterion. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

One uniform prime \(p_n\) drawn independently in each bit-length dyad also recovers the radius almost surely for each fixed \(K\). The probability of \(M_{n,K}(p_n)>2e^{-ne_*}\) is summable by (3) and \(2e_*<\ln2\). The replicated lower bound for each fixed near-minimizing unit holds on a positive fraction of every sufficiently large shell, hence infinitely often almost surely by independence. Take a countable minimizing sequence to get \(\limsup_n M_{n,K}(p_n)^{1/n}=e^{-e_*}\). Thus \(\sum_n z^nM_{n,K}(p_n)^2\) has almost surely the same radius as (2).

## The Abel moments at the boundary

Write \(a_n=\mathbb E_p M_{n,K}(p)^2\) and define the Laplace transform of the discrete measure \(\sum_n a_n\delta_n\) by \(F_K(s)=\sum_n a_n e^{-sn}\). Its moments at zero have the exact exponential scale
\[
    \lim_{j\to\infty}
       \left(\frac{(-1)^j F_K^{(j)}(0^+)}{j!}\right)^{1/j}
       =\frac1{2e_*},                                                  \tag{6}
\]
with value \(+\infty\) at \(e_*=0\). To verify this, compare \(a_n\) using (1) to \(e^{-hn}\) first for \(h>2e_*\), then for \(0<h<2e_*\) when available. For the latter exponential sequence the normalized moment has \(j\)-th root tending to \(1/h\): the sum of \(n^j e^{-hn}\) lies between \(e^{-h}\) and \(e^h\) times the integral of \(x^j e^{-hx}\) on the positive line, by unit-interval comparison. Finitely many initial terms have zero limiting normalized root. Let the comparison rates approach \(2e_*\).

Unconditionally, for all sufficiently large \(j\) the left side before taking the limit is at most
\[
                       C\left(\frac{\ln j}{\ln\ln j}\right)^3.         \tag{7}
\]
Indeed for \(j\le n\le j^2\) the preceding stretched exponential is bounded by \(C\exp[-c'n(\ln\ln j/\ln j)^3]\), to which the same integral comparison applies. Terms with \(n<j\) cost at most \(C^j j!\) in total since \(a_n\le1\). Above \(j^2\) one has \(j\ln n=o(n(\ln\ln n/\ln n)^3)\) uniformly, so the remaining unnormalized sum tends to zero. A bound independent of \(j\) on the normalized root in (7) would prove Lehmer. In particular, the outstanding strengthening has an explicit logarithmic size and involves an ordinary positive moment.

## A sum over the whole field at a fixed Abel parameter

For a fixed \(1/2<\tau<1\) put \(w(a,b)=(b-\tau a)_+^2\). At each prime form
\[
 D_n(\tau)=\mathbb E_p\left|
      \sum_{y\in\mathbb F_p^\times} w(c_n(y),c_{n+1}(y))-
      \sum_{\substack{q\mid p-1\\\varphi(q)\le n}}\varphi(q)
                w(c_n(\zeta_q),c_{n+1}(\zeta_q))\right|,              \tag{4}
\]
where \(\zeta_q\) is a primitive complex root of unity. The second sum is computable from cyclotomic polynomials and the small divisors of \(p-1\). Then
\[
 \text{Lehmer's conjecture}\quad\Longleftrightarrow\quad
        \exists\,\tau\in(1/2,1):\quad
                      \sum_{n\ge1}2^{n/2}D_n(\tau)<\infty .           \tag{5}
\]
Every series \(\sum D_n(\tau)z^n\) has finite Abel derivatives of all orders at one, including when Lehmer fails.

To check the subtraction, \(w\) is uniformly Lipschitz on \([0,1]^2\). Each prime-root excess at a root of \(\Phi_q\) is nonnegative and has the same single-word norm bound as in (3), now for each of the two widths. Summing over \(q\le2n^2\) and averaging costs \(O((1+n)^C2^{-n})\). Consequently \(D_n\) differs by at most this quantity from the mean sum of \(w\) over \(\varphi(\operatorname{ord}_p y)>n\). If the gap holds choose \(\tau\) strictly above the supremum of the native terminal ratios. The two-word estimate for exceptional ratios bounds this last sum by \(O_\tau((1+n)^C2^{-n})\), since \(w\le c_n^2\) on the qualifying marks. This gives convergence in (5), indeed a radius of at least two. Independently of the gap, (3) with the Dobrowolski choice of \(b\) bounds the sum of all squared prefix probabilities at these orders by \(O((1+n)^C b)\) after averaging: below \(2b\) use \(\sum_{y\ne0}c_n(y)\le n+1\), by counting roots of one nonzero tape and the probability \(2^{-n}\) of the zero tape. This proves the Abel derivative statement. [Two-word bound for the exceptional terminal ratios](a-single-terminal-collision-ratio-at-each-prime.md#a-two-word-estimate-moves-the-test-to-half-the-binary-width)

For the converse, a fixed unit with \(M(\beta)<\min(1/\tau,\sqrt2)\) forces \(\liminf D_n(\tau)^{1/n}\ge M(\beta)^{-2}\). Choose \(h>\ln M(\beta)\) below \((\ln2)/2\). There exists a fixed arbitrarily large \(u\) with \(r_u(\beta)>\tau\) by the embedding count and telescoping. Both \(c_u(\beta)\) and \(c_{u+1}(\beta)\) are at least \(e^{-h j}\) at their respective lengths \(j\). The same radical interval then gives \(c_n\ge e^{-hn}\) natively. At all but a vanishing fraction of primes, the absolute modular excess at both widths is at most a small fixed multiple of \(e^{-hn}\) simultaneously for these radicals: the one-word norm estimate over the \(O(n)\) labels costs \(O_{\beta,u,h}(n\ln n\,e^{hn})\) primes. Use the fixed positive fraction of root primes supplied by the replication argument to retain high order. Each resulting \(w\) is at least a positive constant times \(e^{-2hn}\). The subtraction error is smaller since \(2h<\ln2\). Send \(h\downarrow\ln M(\beta)\). In particular at \(\tau=0.85\) the series in (5) diverges by the degree-ten example, whose squared measure is below \(\sqrt2\). Under failure this reasoning gives \(\lim_nD_n(\tau)^{1/n}=1\) for every fixed \(\tau<1\), since the whole sum is polynomially bounded. This proves (5).

## Deleting a growing number of multiples of the width

At the order cutoff \(2n^2\), let \(K_n\ge0\) be any deterministic sequence satisfying
\[
       \limsup_{n\to\infty}
              \frac{\ln(2+K_n)\,\ln\ln n}{\ln n}<\ln2 .                \tag{8}
\]
Then (1) holds with \(M_{n,K_n}\) for every fixed \(0<t\le4\). In particular (2) with these deletions has the same radius and the same boundary criterion. The upper estimates hold after any number of deletions. For the lower estimate we construct more than \(nK_n\) qualifying marks on a prime proportion at least \(n^{-2a-o(1)}\) in each sufficiently large dyad, for a constant \(a<1\).

Fix a nontorsion unit \(\beta\) of degree \(d\) and a tolerance \(\epsilon>0\). Fix \(u\ge1\) large enough that at \(j=u,u+1\) one has \(c_j(\beta)\ge \exp[-j(e(\beta)+\epsilon)]\). All of \(\beta,d,u,\epsilon\) are fixed before \(n\) grows. Choose \(0<a<1\) with \(a\ln2\) strictly greater than the limsup in (8), and take \(D=\prod_{\ell\le a\ln n}\ell\), over primes. The prime number theorem gives \(D=n^{a+o(1)}\) and \(\ln\tau(D)=(a\ln2+o(1))\ln n/\ln\ln n\), where \(\tau(D)\) denotes the number of divisors. Thus \(\tau(D)/[(1+K_n)\ln n]\to\infty\).

A proportion \(\gg_\beta1/[D\varphi(D)]\) of the dyadic primes satisfy \(D\mid p-1\) and have a reduction \(z\) of \(\beta\) which is a \(D\)-th power. To check uniformity, take the fixed normal closure \(K\) of \(\mathbb Q(\beta)\), \(E=K(\zeta_D)\), and \(L=E(\beta^{1/D})\). The extension \(L/K\) is Galois; \(\operatorname{Gal}(L/E)\) is cyclic, and \([L:K]\le D\varphi(D)\). For the identity class of \(L/K\) the abelian-subgroup form of effective Chebotarev has degree parameter \([E:\mathbb Q]\ll_\beta D\), and logarithmic parameter
\[
 \ln\!\big(|\Delta_E|Q[E:\mathbb Q]^{[E:\mathbb Q]}\big)
             \ll_\beta D\ln(2D),
\]
where \(Q\) is the largest norm of a finite character conductor over \(E\). Indeed the cyclotomic extension gives \(\ln|\Delta_E|\ll_\beta [E:\mathbb Q]\ln(2D)\), and the Kummer conductors divide \(D^2\mathcal O_E\). At a prime \(\ell\mid D\) only the \(\ell\)-radical factor may ramify. Its relative degree is one or \(\ell\); in degree \(\ell\) its binomial discriminant divides \((\ell)^\ell\), and its \(\ell-1\) faithful characters have identical local conductor. At primes away from \(D\) all the binomials have unit discriminant. These estimates give relative \(o(1)\) errors at both dyadic endpoints. [Kummer conductor calculation and split-prime estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-prime-mean-of-the-largest-binary-collision-class.md#a-larger-class-on-sparse-primes-in-each-dyad) · [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3)

A possible exceptional zero is a zero of the zeta function of \(E\) or a quadratic subextension \(E'/E\) of \(L/E\). In both cases the absolute log discriminant is \(O_\beta(D\ln(2D))\), by the conductor–discriminant formula. The field in question is almost normal over \(\mathbb Q\), since \(E/\mathbb Q\) is normal. If the zero is within \(1/(16\ln|\Delta_{E'}|)\) of one (with \(E'=E\) in the first case), Stark's descent places it in a rational quadratic subfield. Its conductor is \(O_\beta(D)\) since its odd part is squarefree and it can ramify only at divisors of \(D\Delta_K\). The effective quadratic bound \(1-\beta_1\gg f^{-1/2}/\ln^2(2f)\) at conductor \(f\) then gives \((1-\beta_1)\ln p\to\infty\); this also follows immediately outside Stark's interval. The exceptional term is therefore negligible. Effective Chebotarev supplies \(\gg_\beta X/([L:K]\ln X)\) completely split \(K\)-prime ideals in the dyad, \(X=2^{n-1}\). Only \(O_\beta(\sqrt X)\) have residue degree greater than one over \(\mathbb Q\); at most \([K:\mathbb Q]\) lie over one rational prime. This proves the stated proportion. Discard primes where any reduction of \(\beta\) has order at most \(2n^2\). Their number is \(O_\beta(n^4)\) by summing the log norms of \(\beta^i-1\) through that cutoff. [Stark, Lemma 10](https://doi.org/10.1007/BF01405166) · [Almost-normal descent with the constant 16, Theorem 6](https://gaati.org/zykin/zykin/2005_BS.pdf#page=4)

For each \(e\mid D\) choose a prime \(v\) in
\[
              \frac{n}{e(u+1)}<v\le\frac{n}{eu}.
\]
There are \(\asymp_u n/(e\ln n)\) candidates, with constants also allowed to depend on the fixed \(a\). This uses only the ordinary prime number theorem on intervals of fixed endpoint ratio with lower endpoint at least \(n^{1-a-o(1)}\). In particular each \(v>a\ln n\) and \(v\nmid D\). Count a candidate \((e,v)\) with weight \(e\), and call the sum for a given prime \(v\) its weight \(w_v\). Write \(T=\sum_vw_v\). Then
\[
 T\asymp_{a,u}\frac{n\tau(D)}{\ln n},\qquad
 \max_v w_v\le D\tau(D)=o(T),\qquad
 \sum_v\frac{w_v}{v-1}\ll_{a,u}\frac{D\tau(D)}{\ln n}.
\]
The last estimate follows by summing for each \(e\) the number of candidates times \(O_u(e/n)\), and then multiplying by its weight \(e\).

At primes \(p\equiv1\bmod D\), let \(B_p=\sum_{v\mid p-1}w_v\). Fix an integer \(h>a/(1-a)\). If \(B_p>T/2\), the weighted sum over ordered \(h\)-tuples of **distinct** primes among the bad \(v\)'s is \(\gg_h T^h\). Each successive choice discards at most \(h\max_vw_v=o(T)\) from the available weight. Brun–Titchmarsh at the modulus \(D v_1\cdots v_h\le D n^h\) gives
\[
 \Pr_p(p\equiv1\bmod D,\ B_p>T/2)
   \ll_h \frac{1}{\varphi(D)}
          \left(\frac{\sum_v w_v/(v-1)}{T}\right)^h
   \ll_{a,u,h} \frac{(D/n)^h}{\varphi(D)}
   =o\!\left(\frac1{D\varphi(D)}\right).
\]
The moduli are polynomial in \(n\), so the dyadic estimate is uniform. This deletes a smaller absolute proportion than the supply of split primes.

At every remaining split prime, \(k=ev\) satisfies \(\gcd(k,p-1)=e\) for each retained pair, and \(y^k=z\) has exactly \(e\) solutions since \(z\) is a \(D\)-th power. The identity \(e=\gcd(k,D)\) recovers \((e,v)\) from \(k\). Two different \(k\)'s cannot share a solution: its order is at least that of \(z\), hence exceeds \(2n^2\), while \(|k-k'|\le n\). This supplies at least \(T/2>nK_n\) distinct eligible marks. Write \(n=ku+w\), \(0\le w<k\). Equality at \(\beta\) of the two native words separately on each of the \(k\) exponent lanes forces equality at \(y\) after reduction, hence
\[
       c_n(y)\ge c_u(\beta)^{k-w}c_{u+1}(\beta)^w
                       \ge e^{-n(e(\beta)+\epsilon)} .
\]
This uses independent bits on the disjoint lanes and requires no irreducibility of a radical polynomial. The prime proportion \(\gg_\beta1/[D\varphi(D)]\) costs \(o(n)\) in the logarithm. Letting \(n\to\infty\) first, then taking \(e(\beta)\) down to \(e_*\) and \(\epsilon\) down to zero, proves the claim.
