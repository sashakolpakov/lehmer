# How quickly the powers of an arbitrary slow generator recover binary growth

Write \(S_m(y)=\{\sum_{i<m}b_i y^i:b_i\in\{0,1\}\}\) in \(\mathbb F_p\). Let \(c_m(y)\) be the probability that two independent fair words give the same value. Put \(u_m(y)=c_m(y)-2^{-m}\), the probability that **different** words give the same value. All logarithms with subscript 2 count bits.

For all but \(O(X\ln\ln X/(\ln X)^3)\) primes in each sufficiently large interval \([X,2X)\), simultaneously for every \(y\) of order \(>p^{1/3}\), all widths \(2\le w,m\le 2\log_2 p\), and an absolute constant \(C\),
\[
 u_w(y)\sum_{4(w-1)\le k\le p-1}\frac{u_m(y^k)}{k^2}
       \le \frac{C(\ln p)^6}{p}.                                      \tag{1}
\]
The same estimate holds whenever \(\operatorname{ord}_p(y)>2(w-1)^2\). No algebraic source or congruence condition on \(k\) is assumed. In particular this controls *all* powers in a short interval, even when the base is chosen after the prime.

## Consequences at the width of the original question

Let \(n=\lfloor\log_2 p\rfloor\), \(B=1/c_n(y)\) and \(E=\log_2 B\). We have \(B\le |S_n(y)|\). If \(E\le n-1\), take \(w=\lceil E\rceil+1\le n\). Adding independent bits decreases the collision probability, so \(u_w(y)\ge c_n(y)/2\). At every \(k\ge4\lceil E\rceil\) up to \(p-1\), (1) gives
\[
 |S_m(y^k)|\ \ge\ \frac{1}{c_m(y^k)}
        \ \ge\ \frac{1}{2^{-m}+2CB k^2(\ln p)^6/p}.                    \tag{2}
\]
The same proof gives an interval average \(O(BK(\ln p)^6/p)\) for \(u_m(y^k)\) over \(K\le k<2K\) if \(K\ge4\lceil E\rceil\) and \(2K\le p\).

* If \(|S_n(y)|=p^{o(1)}\), **every** \(k=p^{o(1)}\) with \(k\ge4\lceil\log_2 |S_n(y)|\rceil\) satisfies \(|S_n(y^k)|=p^{1-o(1)}\). At each fixed \(0<\varepsilon<1\), the first \(m=\lfloor(1-\varepsilon)\log_2p\rfloor\) sites at each such power give \((1-o(1))2^m\) distinct endpoints. Indeed the error in the denominator of (2) is \(p^{-1+o(1)}=o(2^{-m})\). These are statements about ordinary binary words with the full original tape at \(y^k\).
* More quantitatively, \(|S_n(y)|\le p^\delta\) implies \(|S_n(y^k)|\ge p^{1-\delta-2\eta-o(1)}\) throughout \(4\lceil\delta\log_2 p\rceil\le k\le p^\eta\), for fixed \(0<\delta<1\), \(0<2\eta<1-\delta\). For polylogarithmic \(k\) the loss beyond \(\delta\) is only \(O(\ln\ln p/\ln p)\).
* Taking the single explicit exponent \(k=2n\), **at least one of \(y,y^{2n}\) has \(p^{1/2}/(\ln p)^{O(1)}\) or more distinct ordinary binary sums at width \(n\)**, at every eligible base on the retained primes. If \(E>\lfloor n/2\rfloor\), the original base already meets the bound. Otherwise \(4\lceil E\rceil\le2n\) and (2) proves it at the second base.

The power can also preserve the exact order. After a further density-zero exclusion, for every such base with \(E\le n-1\) there is a prime \(k=(4+o(1))E\), coprime to \(p-1\), such that
\[
             B\,|S_n(y^k)|\gg p/(\ln p)^8 .                             \tag{3}
\]
To see uniformity in the observed \(E\), Hölder on the \(n\) Fourier factors gives \(c_n(y)\le p^{-1}\sum_{a\bmod p}\cos^{2n}(\pi a/p)=4^{-n}\binom{2n}{n}\). Multiplication by each nonzero site permutes the frequencies, and \(p>n\) proves the displayed evaluation. Thus \(E\ge(\log_2 n)/2-O(1)\). For every integer \(s\) between \(\lfloor(\log_2 n)/3\rfloor\) and \(n\), take the first two distinct primes at least \(4s\). By the prime number theorem both are \((4+o(1))s\), uniformly as the lower end tends to infinity. If both divide \(p-1\), Brun–Titchmarsh bounds the number of such primes in the dyad by \(O(X/(s^2\ln X))\). Sum over the indicated integers (allow both possible dyadic values of \(n\)) to discard \(O(X/(\ln X\ln\ln X))\) primes. At the others choose an admissible prime for \(s=\lceil E\rceil\). Equation (2) gives (3), and taking a power coprime to \(p-1\) preserves the order. [Brun–Titchmarsh inequality, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

The onset in (2) cannot in general be replaced by \(o(E)\) at a fixed positive support exponent. Take the family from Lehmer's degree-ten Salem number \(\tau\) with \(y^j=x\) a reduction of \(\tau\) and \(j\asymp n\). At natural width it has \(|S_n(y)|\le p^{0.24}\) by choosing the fixed index interval sufficiently small relative to \(n\). Its first \(\lfloor n/5\rfloor\) stride-five positions have distinct binary sums, so conditioning on the other bits gives \(E\ge\lfloor n/5\rfloor\). Thus \(j\asymp E\), yet \(|S_n(y^j)|=|S_n(x)|\le p^{\log_2\tau+o(1)}\) by the fixed-degree embedding bound. These examples occur on a positive proportion of primes and hence survive density-zero exclusions. They do not fix the best constant in front of \(E\). [Common power and faithful stride-five positions](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md#an-unconditional-example-at-stride-five)

## Counting two independent signed returns

Work throughout one dyadic interval and put \(L=\ln(2X)\). Take independent differences \(F,G\) of pairs of fair binary words, with widths \(w,m\) respectively. The zero coefficient polynomial has probability \(2^{-w}\) or \(2^{-m}\). Omit these identically zero inputs. For nonzero \(F\), remove its initial power of \(T\), normalize the leading sign and remove all cyclotomic factors, including their multiplicities. Call the resulting monic integer polynomial \(D\); it may equal one. Every discarded cyclotomic factor has degree at most \(w-1\). Its roots modulo \(p\) have order dividing its index \(j\), where \(j\le2\varphi(j)^2\le2(w-1)^2\). The first inequality follows by multiplying \(q^{a-2}(q-1)^2\) over the exact prime powers \(q^a\) of \(j\); only \(q^a=2\) can supply a factor below one. Consequently, at the stipulated order, \(F(y)=0\) implies \(D(y)=0\).

For each irreducible factor of \(D\) of degree \(d\), Dimitrov's house bound supplies a conjugate \(z\) with \(|z|\ge 2^{1/(4d)}\). For \(k\ge4(w-1)\), \(|z^k|\ge2\). Every nonzero signed polynomial \(G\) is nonzero there: its highest occupied power has larger modulus than the sum of all possible lower powers, including at modulus exactly two. Thus \(R=\operatorname{Res}(D,G(T^k))\) is a nonzero integer. If \(D=1\), take \(R=1\). Any simultaneous modular coincidence \(F(y)=G(y^k)=0\) at an eligible \(y\) forces \(p\mid R\). [Dimitrov, Theorem 1](https://arxiv.org/pdf/1912.12545#page=2)

The product over the complex roots of \(D\) gives
\[
    \ln|R|\le (w-1)\ln m+k(m-1)\ln M(D)
             \le (w-1)\ln m+\tfrac12 k(m-1)\ln w .
\]
Here \(M(D)\le M(F)\le\sqrt{w}\) by multiplicativity, Jensen's inequality and Parseval. A nonzero integer with this logarithmic size has at most \(O((1+k)\ln(2L))\) prime divisors in \([X,2X)\), uniformly for \(w,m\le 2\log_2(2X)\). This estimate is deterministic for each sampled pair.

For each prime form \(Z_p\) by summing \(k^{-2}\Pr(F,G\ne0,\ p\mid R)\) over all these widths and all \(4(w-1)\le k\le2X\). The divisor bound, the \(O(L^2)\) possible width pairs, and the harmonic sum give \(\sum_{X\le p<2X} Z_p\ll L^3\ln(2L)\). Discard primes with \(Z_p>L^6/X\). For each remaining prime and **each** eligible \(y\), independence of the two sampled pairs bounds the left side of (1) by \(Z_p\). The estimate on the number of discarded primes and (1) follow. In particular there is no union cost over the \(p-1\) choices of the base.

At a base with \(o(\ln p)\) bits of collision entropy, the argument puts almost full exponential growth within \(o(\ln p)\) multiplicative steps. The walk at \(y^k\) uses the original exponents \(0,k,\ldots,(n-1)k\). Splitting that longer word into \(k\) consecutive length-\(n\) blocks only gives \(|S_n(y^k)|\le|S_{kn}(y)|\le|S_n(y)|^k\). Taking a \(k\)-th root loses the uniform exponent as \(k\) grows. The unresolved step for Lehmer is obtaining exponential growth using only the original exponents \(0,1,\ldots,n-1\) at every high-order base.

## How many slow root indices one parent can have

There is a converse counting question. Fix \(0<\delta<1/2\), \(0<\eta<(1-2\delta)/3\) and \(n=\lfloor\log_2p\rfloor\). At a parent \(x\) of order greater than \(p^{1/3}\), let
\[
 \mathcal K(x)=\{1\le k\le p^\eta:
       \exists y\in\mathbb F_p^\times,\ y^k=x,\ c_n(y)\ge 2^{-\delta n}\}.
\]
This includes every index admitting a root with \(|S_n(y)|\le 2^{\delta n}\). There is no coprimality condition and each index is counted once. Outside at most \(X^{2\delta+3\eta+o(1)}\) primes of a large dyad, simultaneously for every parent, we obtain
\[
      |\mathcal K(x)|\le C\delta n\,
       \exp[-c\delta^{-1/3}\ln(1/\delta)]                              \tag{4}
\]
for sufficiently small fixed \(\delta\) and all sufficiently large \(X\) depending on \(\delta,\eta\). The constants \(C,c>0\) are absolute.

There is also a statement with no small-\(\delta\) qualification. If \(|\mathcal K(x)|\ge\rho n\) for fixed \(\rho>0\), and its indices have gcd one, the parent is the reduction of one of a fixed finite list of algebraic units. Both the list and the bound \(O_{\delta,\rho}(n)\) on every index in this packet are independent of the prime. The same conclusion applies if any subfamily of that size has gcd one. In particular, even across the whole prime field there are only \(O_{\delta,\rho}(1)\) such parents at each retained prime. For packets with unrestricted gcd the primitive unit in the proof still lies on a fixed finite list.

### A common lift with nearly the measured return probabilities

If the index set is nonempty, fix \(k_0\in\mathcal K(x)\) and a witnessing root \(y_0\). Use independent fair differences \(F,G\), both at width \(n\). For nonzero \(F\), strip the initial monomial and normalize its leading sign. From its roots form the monic integer polynomial
\[
                       H(U)=\prod_{F(\theta)=0}(U-\theta^{k_0})
\]
using the trimmed polynomial, including multiplicities. It has degree below \(n\) and \(\ln M(H)\le (k_0/2)\ln n\). In \(H(T^k)\) take the product \(D\) of all distinct monic irreducible factors over \(\mathbb Q\) that do not divide nonzero \(G\). Then \(R=\operatorname{Res}(D,G)\ne0\) and
\[
             \ln|R|\le (kn)\ln n+ n(k_0/2)\ln n.
\]
Take \(R=1\) for the empty product. Its dyadic prime-divisor count is polynomial in \(n\) times \(k+k_0\). Summing \(\Pr(F,G\ne0,\ p\mid R)\) over dyadic primes, over \(k_0,k\le(2X)^\eta\), and over both possible widths costs \(X^{3\eta+o(1)}\). Discard every prime where this sum over inputs and indices exceeds \(2^{-2\delta n}/16\), using the smaller threshold if there are two widths. This gives the stated exceptional count.

At a remaining prime, \(F(y_0)=0\) with \(F\ne0\) has probability at least \(2^{-\delta n}-2^{-n}\ge2^{-\delta n}/2\). Conditioning on this event, choose one \(F\) for which the sum over \(k\) of the exceptional probabilities over \(G\) is at most \(2^{-\delta n}/8\). Lift \(y_0\) to one root \(\beta_0\) of the trimmed polynomial in \(\overline{\mathbb Q}_p\) with this reduction, and put \(\alpha=\beta_0^{k_0}\). Existence follows by factoring the monic polynomial over this algebraic closure and reducing its integral roots. Then \(\alpha\) is an algebraic unit reducing to \(x\). Its degree is below \(n\), so the large order excludes roots of unity. At this same place lift every chosen \(y_k\) over \(x\) to a root \(\beta_k\) of \(T^k-\alpha\), again by reducing its monic factorization. The minimal polynomial of \(\beta_k\) divides \(H(T^k)\). Whenever \(G(y_k)=0\) and \(G(\beta_k)\ne0\), that minimal polynomial occurs in \(D\), forcing \(p\mid R\). Thus simultaneously for the chosen roots, the native collision probabilities satisfy
\[
                 c_n(\beta_k)\ge c_n(y_k)-2^{-\delta n}/8
                                   \ge 2^{-\delta n}/2 .
\]
This transfers the lower collision estimate without enumerating all signed tests.

### Counting the possible indices

The first \(\min(n,[\mathbb Q(\beta_k):\mathbb Q])\) powers are linearly independent over \(\mathbb Q\), and convolution can only reduce the peak. Hence \([\mathbb Q(\beta_k):\mathbb Q]\le D_*=\delta n+1\) for sufficiently large \(n\). Also \(\ln M(\beta_k)\le H_*=I^{-1}((\delta+1/n)\ln2)\), where the finite binary maximum-atom bound gives \(c_n(\beta)\le\exp[-nI(\ln M(\beta))]\) and \(I(t)=t+O(t^2)\) near zero. In particular \(H_*=O(\delta)\) for small fixed \(\delta\). [Finite binary maximum-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Write \(K=\mathbb Q(\alpha)\), \(d=[K:\mathbb Q]\) and \(\alpha=\xi\gamma^e\), where \(\xi\) is a root of unity in \(K\), \(e\ge1\), and \(\gamma\) is primitive in the free unit group modulo torsion. Put \(H_0=d\,h(\gamma)>0\) for the absolute logarithmic Weil height \(h\). At index \(k\), write \(a=[\mathbb Q(\beta_k):K]\), \(g=\gcd(k,e)\), \(j=k/g\) and \(t=e/g\). The field norm of \(\beta_k\) is a unit whose \(k\)-th power is \(\alpha^a\). In the free unit group, primitivity therefore gives \(k\mid ea\), hence \(j\mid a\). Heights give \(\ln M(\beta_k)=a e H_0/k\ge tH_0\). Consequently
\[
          j\le D_*/d,\qquad t\le H_*/H_0,\qquad k=e j/t.
\]
Each ordered pair \((j,t)\) supplies at most one index. Thus
\[
               |\mathcal K(x)|\le \frac{D_*H_*}{dH_0}.                 \tag{5}
\]

The same right side bounds the numerator and denominator of **every reduced ratio of two observed indices**. In fact \(k_1/k_2=j_1t_2/(j_2t_1)\), and each cross product is at most \(D_*H_* /(dH_0)\). Thus at most one prime index exceeding this bound can occur, even when the allowed search interval is polynomial in \(p\).

For clarity, apply Dobrowolski's lower bound to \(d'=[\mathbb Q(\gamma):\mathbb Q]\le d\). Since \(H_0=(d/d')\ln M(\gamma)\), it implies \(H_0\ge c_0(\ln\ln(6d)/\ln(6d))^3\) after adjusting the absolute constant at small degrees. As \(H_0\le H_*=O(\delta)\), this forces \(\ln(6d)\ge c_1\delta^{-1/3}\ln(1/\delta)\) for small \(\delta\). Also \(1/(dH_0)\le C_1 d^{-1/2}\) at all degrees. Substitution in (5), with \(D_*\le2\delta n\), proves (4). [Voutier, effective degree bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7417.pdf)

If the observed count is at least \(\rho n\), (5) bounds \(dH_0\) in terms of \(\delta,\rho\). The same lower bound now bounds \(d\) above and \(H_0\) below by constants depending on those parameters. Let \(A\) be the least common multiple of all integers up to \(\lfloor H_*/H_0\rfloor\). Every index is a multiple of \(e/\gcd(e,A)\), since it is a multiple of \(e/t\) with \(t\mid e\) and \(t\mid A\). If the indices have gcd one, \(e\mid A\), so \(e\) is bounded, \(k\le e D_*/d=O_{\delta,\rho}(n)\), and \(\ln M(\alpha)=e H_0\) is bounded. Bounds for degree and Mahler measure leave only finitely many monic integer minimal polynomials, by their elementary symmetric coefficients. The degree and measure bounds for \(\gamma\) hold even with unrestricted gcd. [Related inverse for two interleaved lists](how-many-weak-two-lane-roots-can-have-one-common-power.md)

The coefficient of \(n\) in (4) tends to zero as \(\delta\downarrow0\). The finite-group gap would follow from a bound \(o(n)\) at **one fixed positive** \(\delta\) for all high-order parents outside a density-zero set of primes: failure of Lehmer would give a positive proportion of primes with at least \(c_\delta n\) distinct such indices. The constants \(c_\delta\) supplied by that construction can depend on the source, so (4) still permits them. [Construction at a common parent](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md#linearly-many-root-indices-on-a-positive-proportion-of-primes)
