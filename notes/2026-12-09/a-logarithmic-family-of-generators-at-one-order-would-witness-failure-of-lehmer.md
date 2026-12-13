# A logarithmic family of generators at one order would witness failure of Lehmer

Let \(S_n(x)\) be the set of binary subset sums of \(1,x,\ldots,x^{n-1}\) in \(\mathbb F_p\). Fix integers \(r\ge5,\ t\ge2\) and reals \(\kappa,\epsilon>0\). Write
\[
 m=\lfloor(\log_2p)/r\rfloor,\qquad A_y=S_m(y^r),\quad C_y=S_{rm}(y),\quad D_y=C_y-C_y .
\]
Consider subsets \(Y\) of elements of **one exact order** \(N>p^{1/3}\) satisfying the following conditions.

1. For each \(y\in Y\), \(|A_y+yA_y|\le |A_y|^{1+\kappa}\) and \(|D_y|\le p^\epsilon\).
2. For every \(y\in Y\) and every \(t-1\) distinct \(z_1,\ldots,z_{t-1}\in Y\setminus\{y\}\), the map
\[
     (u_0,\ldots,u_{t-1})\longmapsto u_0+\sum_{i=1}^{t-1}z_i u_i
               \quad\text{on } C_y^t
\]
is injective. We require the same for each smaller number of directions.
3. At every base \(y\) the other generators together cover the whole field, \(C_y+\sum_{z\in Y\setminus\{y\}}z C_y=\mathbb F_p\). In the constructed families a fixed number of partners suffices, as shown in (6).

Let \(T_{r,\kappa,t,\epsilon}(p)\) be the maximum size of such a subset, with maximum zero if no eligible element exists. Then **Lehmer's conjecture is equivalent to the existence of fixed parameters as above for which \(T_{r,\kappa,t,\epsilon}(p)=o(\ln p)\) outside a set of primes of density zero.** In fact if Lehmer fails, then for every choice of the four parameters there are \(c,\delta>0\) such that for all sufficiently large \(X\), at least \(\delta X/\ln X\) primes in \([X,2X)\) have \(T_{r,\kappa,t,\epsilon}(p)\ge c\ln p\). The generators can all be chosen as roots of a common \(x\) with distinct root indices in a single interval \([M,2M)\) of length comparable to \(\ln p\). The constants can depend on the four parameters and the chosen algebraic unit.

## Two counts at one algebraic unit

If Lehmer holds, the binary growth criterion gives some \(r\ge5,\kappa>0\) for which the first inequality in condition 1 has no eligible solutions outside a density-zero set. This suffices for the forward implication. For the converse, assume failure and put \(\eta=\min(\epsilon/2,1/(4t))\). Choose a fixed nontorsion algebraic unit \(\alpha\) whose distinct conjugates have nontorsion ratios, with \(H=\ln M(\alpha)>0\) as small as needed. Taking products within torsion-ratio classes preserves \(H\) and gives the stated condition. Put \(K=\mathbb Q(\alpha)\), \(d=[K:\mathbb Q]\), \(g=\alpha^r\), \(a_u=|S_u(g)|\) and \(b_u=|S_u(g)+\alpha S_u(g)|\). The finite binary estimate gives \(\ln a_u\ge u I(rH)\), where \(I(h)/h\to1\) as \(h\downarrow0\). Norm packing on \(S_{ru}(\alpha)\) gives \(\ln b_u\le ruH+O_\alpha(d\ln(2ru))\). Choose \(H<\eta\ln2/3\) small enough that eventually \(\ln(b_u/a_u)\le(\kappa/2)\ln a_u\). Choose \(u_0\) large enough that \(3\ln2\le(\kappa/2)\ln a_u\) for all \(u\ge u_0\). We enlarge \(u_0\) below while keeping \(\alpha\) fixed. [Prime-field criterion, power-class reduction and finite binary bound](a-two-dilate-expansion-test-on-the-original-prime-cycle.md)

For a dyad use \(m_0=\lfloor(\log_2 X)/r\rfloor\) and \(M=\lfloor m_0/(3u_0)\rfloor\). For \(M\le k<2M\) and either possible width in the dyad, \(u=\lfloor m/k\rfloor\) lies between \(u_0\) and \(4u_0\) once \(X\) is large. Select odd \(k\equiv1\bmod r\) whose prime divisors avoid the finite set of primes \(q\) such that \(\alpha\in K^q\). Finiteness follows from the image of this nontorsion unit in the free part of the unit group. The binomial irreducibility criterion gives irreducibility of \(T^k-\alpha\) over \(K\). The same holds with \(k\) replaced by any least common multiple of selected indices. [Vahlen–Capelli criterion, Theorem 8.2](https://arxiv.org/pdf/0904.3057#page=27)

Fix a root \(\beta^k=\alpha\) and put \(K_k=K(\beta)\). For a field element at this root use a star for the corresponding sets \(A_*,C_*,D_*\) at the width \(m\). The \(k\) powers \(\beta^{ri}\), \(0\le i<k\), form a \(K\)-basis since \(r\) is coprime to \(k\). At width \(ku\) the first lane has exactly \(a_u^k\) endpoints. Multiplication by \(\beta\) permutes the coordinates and multiplies each by \(\alpha\) or \(\alpha^{1-r}\). Indeed, indexing the new coordinate by \(j\), the integer \((ri+1-rj)/k\) is \(1\bmod r\) and lies strictly between \(-r\) and \(r\). With scalar \(\alpha^{1-r}=\alpha/g\), the second list differs from \(\alpha S_u(g)\) by dropping one site and adjoining one site. The common \(u-1\) sites show that the sum has at most \(2b_u\) endpoints in that coordinate. The remaining \(m-ku<k\) positions have at most four choices apiece in the mixed sum. Thus
\[
 |A_*|\ge a_u^k,\qquad |A_*+\beta A_*|\le(8b_u)^k
                      \le |A_*|^{1+\kappa}.                           \tag{1}
\]

For the **full signed list** \(D_*\), split the \(rm\) powers into classes modulo \(k\). Their lengths \(v_i\) equal either \(\lfloor rm/k\rfloor\) or \(\lceil rm/k\rceil\). At length \(v\), signed endpoints at \(\alpha\) have at most \((C v)^d e^{vH}\) values. Indeed the embedding radii are \(v\max(1,|\sigma\alpha|)^v\). Distinct algebraic integers are separated in the resulting scaled sup norm by the product of these radii to power \(-1/d\), by taking their difference norm. Packing disjoint sup balls, treating a complex embedding as two real dimensions, gives the asserted count. The product over the \(k\) coordinates bounds
\[
       \ln |D_*|\le rmH+dk\ln(C(1+rm/k)) \le \eta\ln X .                \tag{2}
\]
The second inequality follows by increasing the fixed \(u_0\), since \(k/m\le 1/u_0\), \(rm/k\le 4r(u_0+1)\), and \(rm\le\log_2(2X)\). It holds uniformly over both widths. This direct bound permits any prescribed fixed number \(t\) of directions.

## Linearly many root indices on a positive proportion of primes

Chebotarev gives a positive proportion \(\delta_0\) of primes splitting completely in the fixed normal closure of \(K\) in every sufficiently large dyad. Apart from \(O_\alpha(X^{2/3})\) primes every reducing root \(x\) there has order \(N>p^{1/3}\). A small order would make \(p\) divide the product of \(N_{K/\mathbb Q}(\alpha^j-1)\) for \(1\le j\le (2X)^{1/3}\), whose log absolute value is \(O_\alpha(X^{2/3})\). [Split-prime and high-order argument](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#what-a-sequence-of-small-units-forces-at-actual-primes)

For a fixed large \(Q\), average \(\sum_{Q<q\le 2M,\,q\mid p-1}1/q\) over all primes in the dyad, with \(q\) prime. Brun–Titchmarsh gives an average \(\ll\sum_{q>Q}1/[q(q-1)]\ll1/Q\) uniformly because \(2M=O(\ln X)\). Choose \(Q\) so large that the fraction with sum \(>1/4\) is below \(\delta_0/4\). Fix \(W\) divisible by \(2r\), all primes through \(Q\), and the finite exceptional power primes of \(\alpha\). Start from the \(M/W+O(1)\) indices \(k\equiv1\bmod W\). For each \(q\mid p-1\) not dividing \(W\) up to \(2M\), at most \(M/(Wq)+1\) are multiples, by the Chinese remainder theorem. The total loss is at most \(M/(4W)+O(\pi(2M))\). Since \(W\) is fixed, \(\gg M/W\) indices survive on a fixed positive proportion of split primes. [Montgomery and Vaughan, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

For every surviving \(k\), let \(y_k\) be the unique \(k\)-th root of \(x\) in \(\mathbb F_p^\times\). Each has order \(N\), and equality of two roots would give \(N\mid k-j\), impossible for the distinct indices here. Because the minimal polynomial of \(\beta\) over \(\mathbb Q\) is \(P_\alpha(T^k)\), evaluation at \(y_k\) gives a homomorphism \(\mathbb Z[\beta]\to\mathbb F_p\) reducing \(\alpha\) to \(x\). For any fixed candidate index and width, exclude all primes dividing the norms of nonzero members of \(D_*\). Each norm has logarithm at most \(dk\ln(rm)+rmH=O_{\alpha,r}(m\ln(2m))\), by the signed word representative and \(M(\beta)=M(\alpha)\). There are at most \(X^{\eta+o(1)}\) excluded primes by (2), including every candidate and both widths. On the rest reduction preserves the cardinality of every subset of \(C_*\), in particular the two sets in (1). It also gives \(|D_{y_k}|\le |D_*|\). This proves condition 1.

## Simultaneous injectivity in the other generators

Fix \(s\le t\) with \(s\ge2\), one base index \(k\), and distinct other indices \(j_1,\ldots,j_{s-1}\). Put \(L=\operatorname{lcm}(k,j_1,\ldots,j_{s-1})\) and choose \(\delta^L=\alpha\). We can now work coherently in \(K(\delta)\) with \(\beta_k=\delta^{L/k}\), \(\beta_j=\delta^{L/j}\). Changing the earlier root choice only conjugates its counts and norms. Since \(T^L-\alpha\) is irreducible, the powers \(1,\delta,\ldots,\delta^{L/k-1}\) form a basis over \(K(\beta_k)\). The exponents \(0,L/j_1,\ldots,L/j_{s-1}\) are distinct modulo \(L/k\). Indeed none of the numbers \(k/j_i\) is an integer, and for \(j\ne h\) in \([M,2M)\), \(0<|k/j-k/h|<1\). Therefore
\[
                P_0+\sum_{i=1}^{s-1}P_i\delta^{L/j_i}\ne0              \tag{3}
\]
whenever the \(P_i\) in \(D_*(\beta_k)\) are not all zero.

A nonzero integer norm in (3) has logarithm polynomial in \(m\), uniformly over the indices. Indeed \(L\le (2M)^s\), and each term is a signed polynomial of coefficient one-norm at most \(rm\) and degree at most \(rmL/k+L\) in \(\delta\). The norm is at most \((srm)^{dL}\exp[(rmL/k+L)H]\) since \(M(\delta)=M(\alpha)\). There are at most \(X^{s\eta}\) coefficient tuples per index choice by (2). Over all choices of indices, all \(2\le s\le t\), and both widths, at most \(X^{t\eta+o(1)}\) primes divide one of these nonzero norms. This has density zero. For a surviving prime \(\gcd(L,p-1)=1\), and reducing \(\delta\) to the unique \(L\)-th root of \(x\) sends each \(\delta^{L/j_i}\) to \(y_{j_i}\). A collision between distinct tuples in \(C_{y_k}^s\) would make (3) vanish modulo \(p\). This proves condition 2 at the original prime. The exact coverage argument below proves condition 3 and completes the equivalence.

## How many residues can the other generators reach?

There are two estimates at different widths. Both hold simultaneously for the families constructed above. The first concerns exact injectivity for a growing number of directions. For every fixed \(0<\rho<1\) the family can be chosen so that, for any base \(y\), any \(s-1\) other distinct generators, and any \(h\ge1\) with \(sh\le(1-\rho)\log_3 p\), their sum map is injective on \(S_h(y)^s\). When \(h\le M\), this counts exactly \(2^{sh}\) different residues. In fact a single column at width \(h\le M\le k\) has \(2^h\) values by independence of the powers below \(k\); reduction preserves the count since \(h\le rm\).

To prove the assertion for growing \(s\), order the other indices increasingly. There are at most \(M2^M\) configurations of base and partner set, and \(O(\ln X)\) choices of \(h\). For a fixed configuration there are at most \(3^{sh}\) signed word tests. Ignore those for which every native coefficient value is zero. Every remaining norm in (3) is a nonzero integer. Here \(L\) divides \(\operatorname{lcm}(1,\ldots,2M)\), whose logarithm is \(O(M)\) by the elementary Chebyshev estimate. The logarithm of each norm is at most \(\exp(O(M))(\ln X)^{O(1)}\) by the same degree and coefficient bound as in (3), now with \(h\) sites per column. In the dyad, the number of excluded primes is at most \(X^{1-\rho+O_r(1/u_0)+o(1)}\). Enlarge the fixed \(u_0\) to put the exponent strictly below one.

The second estimate reaches almost the size of the entire field in logarithmic scale. There is a fixed integer \(s\), depending on the chosen parameters and unit, such that **every choice** of \(s-1\) other generators at every base \(y\) gives
\[
 \left|S_h(y)+z_1 S_h(y)+\cdots+z_{s-1}S_h(y)\right|
                 \gg_{s,\alpha,r} \frac{p}{(\ln p)^{2s+4}},
            \qquad h=\lceil(\log_2p)/s\rceil .                         \tag{4}
\]
For example fix \(s>10r(u_0+1)\), so \(h\le M\). Before reduction every one of the \(2^{sh}\) binary words gives a different value by the field basis argument. Fix a configuration of indices, a width \(h\), and two different binary words. Their nonzero difference norm has log absolute value \(O_{\alpha,s,r}(m^{s+1})\), since now \(L=O(m^s)\). Only \(O_{\alpha,s,r}(m^{s+1})\) primes can divide it. Average this bound over two uniform independent words, counting only different-word pairs. Then sum over the \(O(m^s)\) configurations and the at most two possible \(h\) in the dyad. The sum over dyadic primes of these extra collision probabilities, defined as the probabilities that the corresponding nonzero norms are divisible by the prime, is \(O_{\alpha,s,r}(m^{2s+1})\). Thus outside \(O_{\alpha,s,r}(X/m^3)\) primes the extra collision probability for every configuration is at most \(m^{2s+4}/X\). The identical-word probability is \(2^{-sh}\le 1/p\) at the actual width. Cauchy–Schwarz bounds the number of distinct sums below by the reciprocal of their total collision probability. This proves (4), simultaneously on a positive proportion of primes in every sufficiently large dyad.

## Exact coverage with the original binary lists

There is a fixed \(s\) such that **at each base \(y\) in the family one can choose \(s-1\) other generators from the same family with**
\[
                 C_y+z_1 C_y+\cdots+z_{s-1}C_y=\mathbb F_p .           \tag{6}
\]
All coefficients within the lists are binary and the width is the original \(rm\). The choice of partners may depend on the base. This conclusion also holds for the unconditional Salem example below.

Keep \(u_0,W\) fixed as above, set \(J=18\), and choose \(s>10000r(u_0+1)\). Choose a fixed integer \(B\) sufficiently large relative to \(W,s\). On every good prime from the reciprocal-prime sieve, there are at least \(s+1\) integers \(a\in[B,9B/8)\) with \(a\equiv1\bmod W\) and \(\gcd(a,p-1)=1\). Indeed the count begins at \(B/(8W)+O(1)\), loses at most a quarter of this main term from reciprocal sums, and has error \(O(\pi(2B)+1)\), smaller than a quarter of the main term by choice of \(B\). The same argument in \([9M/(8B),5M/(4B))\) gives an integer \(D\equiv1\bmod W\) coprime to \(p-1\), since \(B,W\) are now fixed and \(M\) increases. The indices \(Da\) all lie in \([M,2M)\) and pass the original eligibility conditions. In defining the family take all eligible indices in that interval.

For any base index \(k\), choose \(s-1\) distinct other indices among these \(Da\). With \(h=\lceil(\log_2p)/s\rceil\), let
\[
                      U=S_h(y)+\sum_{i=1}^{s-1} z_i S_h(y).
\]
There are \(2^{sh}\) distinct native sums as in (4). Now \(L\) divides \(kD\operatorname{lcm}(1,\ldots,2B)\), so \(L=O_B(m^2)\), irrespective of \(s\). There are \(O_B(m^2)\) possible layouts over the entire dyad, counting \(k,D\), the fixed finite choices of the \(a\)'s and both widths. For each distinct pair of bit strings the log absolute norm of its difference is \(O_{\alpha,B,s}(m^2\ln(2m))\). This follows from the bound used in (3), since \(h/k=O(1)\). Averaging over bit pairs and summing over layouts bounds the sum over primes of all extra collision probabilities by \(O_{\alpha,B,s}(m^4\ln(2m))\). At most \(O_{\alpha,B,s}(X\ln(2m)/m^3)\) primes have any such probability above \(m^7/X\). Thus on the remaining good primes every selected \(U\) satisfies \(|U|\gg_{\alpha,B,s}p/m^7\).

For any \(U\subseteq\mathbb F_p\) of size \(b\), let \(E_\lambda\) count ordered quadruples with \(u_1+\lambda u_2=u_3+\lambda u_4\). Counting by whether \(u_2=u_4\) gives
\[
 \sum_{\lambda\in\mathbb F_p}(E_\lambda-b^4/p)=p b^2-b^3\le p b^2.
\]
Each summand is nonnegative. If \(|U+\lambda U|\le p/2\) then \(E_\lambda-b^4/p\ge b^4/p\). Hence at most \(p^2/b^2=O_{\alpha,B,s}(m^{14})\) slopes have this property.

Choose \(J\) intervals of exponents in \([h,M/2]\), each of length \(\gg_J M\), spaced at least \(h\) apart. This fits because \(h<M/(10J)\) for the chosen \(s\) and large \(X\). The \(\gg_{\alpha,r,s}m^{18}\) sums \(\lambda=\sum_{j=1}^J y^{e_j}\) taking one exponent per interval are all distinct. The powers below \(M\le k\) are independent before reduction, and reduction on the binary list is faithful. For large \(p\) choose one such \(\lambda\) with \(|U+\lambda U|>p/2\). Write \(V=U+\lambda U\). The intervals of binary positions of length \(h\) starting at \(0,e_1,\ldots,e_J\) are disjoint and lie below \(b_0=\lfloor rm/2\rfloor\). Thus \(V\subseteq S_{b_0}(y)+\sum_i z_i S_{b_0}(y)\), with ordinary binary digits throughout. Both \(V\) and \(y^{b_0}V\) contain more than half the field, so their sum is the whole field. Their two ranges of positions are disjoint and use at most \(rm\) positions. This proves (6).

## How many directions suffice for independent fair bits?

Let \(s_{\min}(y)\) count the least total number of directions in (6), including the unscaled column. For every fixed \(\theta>0\) one can retain a family of size \(\gg\ln p\), still on a positive proportion of the primes in every sufficiently large dyad, such that at every base
\[
 \frac{\ln 2}{(1+\theta)H}\ \le\ s_{\min}(y)\
                \le\ s=\left\lfloor\frac{5\ln 2}{I(H)}\right\rfloor+1 . \tag{7}
\]
The upper bound gives pointwise mixing for **independent fair bits at every site of every one of the \(s\) full lists**. The constants in (7) are independent of degree and stride. For the lower bound increase \(u_0\) in (2) so \(\ln |C_y|\le (1+\theta)rmH\). An \(s'\)-column sum has at most \(|C_y|^{s'}\) outputs and \(\ln p\ge rm\ln2\). Since \(I(H)/H\to1\) at zero, these bounds determine the order of the number of necessary columns along small-measure sources.

For the upper bound fix \(\Delta>0\) such that \(sI(H)>(5+\Delta)\ln2\), and set \(h=\lfloor rm/(5+\Delta)\rfloor\). Increase \(u_0\) until \(5h+3k\le rm\) for every candidate \(k\). Select clusters with indices \(Da\) as in (6), and now take **the base as well as its partners from the same cluster**. Each \(D\) has only \(O_B(1)\) potential layouts and their least common multiples are \(O_B(m)\). For a fair binary prefix at \(\beta_k\) the largest native atom is at most \(e^{-h I(H)}\), since \(M(\beta_k)=e^H\). The basis argument separates the \(s\) signed coefficient values in the native sum. Its collision probability is therefore at most \(e^{-shI(H)}\le1/p\) for large \(p\). The nontrivial pairs remaining after omitting all native coincidences have difference norms with log absolute value \(O_{\alpha,B,s}(m\ln(2m))\) by (3) and \(h/k=O_{u_0,r}(1)\). Each norm has only \(O_{\alpha,B,s}(\ln(2m))\) prime divisors in this dyad. [Largest binary word fiber at finite width](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Let \(\mu\) be the corresponding prime-field distribution of \(s\) independent mixed prefixes. Use norm divisibility to majorize its extra collisions uniformly in the marked root. Averaging over fair words and summing over all \(D\), all layouts per \(D\) and both possible widths bounds the sum of the extra collision probabilities over all dyadic primes by \(O_{\alpha,B,s}(m\ln(2m))\). The number of pairs \((p,D)\) with any layout exceeding \(m^{9/8}/X\) is \(O_{\alpha,B,s}(X\ln(2m)/m^{1/8})=o(X)\). Before this deletion a positive proportion of primes have \(\gg_{B,W}m\) eligible \(D\)'s apiece by the progression sieve above. Removing primes losing at least half that lower bound costs \(o(X/\ln X)\) primes. At each remaining good prime take the union of its surviving clusters of eligible indices. Each cluster has at least \(s+1\) members and an index belongs to at most \(2B\) clusters. This gives \(\gg\ln p\) distinct generators. For each base choose \(s-1\) other generators from one of its clusters. On this layout
\[
                         c=\sum_v\mu(v)^2\ll_{\alpha,B,s}m^{9/8}/p .
\]

Here is the Fourier estimate on a dissociated set of frequencies \(\Lambda\) in \(\mathbb F_p\). Use the transform of a probability measure with \(\widehat\mu(0)=1\). Then
\[
        \sum_{\xi\in\Lambda}|\widehat\mu(\xi)|^2
                  \le 4D_{\rm KL}(\mu\Vert\mathrm{unif})\le4\ln(pc).
\]
For each character choose its phase so its real part has \(\mu\)-expectation \(w_\xi=|\widehat\mu(\xi)|\). The product of the factors \(1+(w_\xi/2)\operatorname{Re}(\text{phased character})\) has uniform mean one. Indeed all its nonconstant terms have signed frequencies from distinct members of \(\Lambda\), whose sums are nonzero by dissociation. The expectation of its logarithm under \(\mu\) is at most the relative entropy, by Jensen, and at least \(\sum_\xi w_\xi^2/4\) by \(\ln(1+z)\ge z-z^2\) for \(|z|\le1/2\). The last entropy bound is Jensen applied to \(\ln(p\mu(v))\). This is the Riesz product argument for Chang's large-spectrum inequality. [Lee, *Covering the Large Spectrum and Generalized Riesz Products*](https://doi.org/10.1137/15M1048604)

Let \(\sigma\) be the law using independent fair bits in all \(s\) columns and all \(rm\) positions. Reserve two disjoint \(h\)-site windows at sites \(0\) and \(h\). Each of the following three disjoint intervals of \(h+k\) positions can contain an \(h\)-site window starting at any of the first \(k\) sites of that interval. For each fixed \(\xi\ne0\) those \(k\) starting frequencies are a common nonzero scalar times \(1,y,\ldots,y^{k-1}\), a dissociated set in \(\mathbb F_p\). The first \(k\) powers are independent over \(K\) natively and reduction preserves their binary subset sums. The Fourier estimate gives a window in each interval with multiplier of modulus \(\ll_{\alpha,r,s}\sqrt{\ln(2m)/m}\), since \(k\asymp_{\alpha,r,s}m\). This choice may depend on \(\xi\). All chosen windows are disjoint, the full walk uses their independent bits, and every unused Fourier factor has modulus at most one. By Cauchy–Schwarz and Plancherel the two reserved windows contribute \(\sum_\xi|\widehat\mu(\xi)\widehat\mu(y^h\xi)|\le pc\). Fourier inversion therefore gives
\[
 \max_{v\in\mathbb F_p}|p\sigma(v)-1|
     \le\sum_{\xi\ne0}|\widehat\sigma(\xi)|
     \ll_{\alpha,B,s}m^{-3/8}(\ln(2m))^{3/2}=o(1).                     \tag{8}
\]
This proves full coverage for the retained family with the number of directions in (7). It also bounds every nonconstant eigenvalue of convolution by the full mixed word law.

## An unconditional example at stride five

Take the actual Salem root \(\tau=1.176280818\ldots\) of Lehmer's degree-ten polynomial. At \(r=5\) and any fixed tolerance \(\xi>0\), a positive proportion of primes in every sufficiently large dyad have \(\gg_\xi\ln p\) generators of a single order \(>p^{1/3}\) with
\[
 |A_y|=2^m,\qquad
 \left|\frac{\ln |A_y+y A_y|}{\ln |A_y|}-5\log_2\tau\right|<\xi ,
 \qquad 5\log_2\tau=1.171162608\ldots .                               \tag{5}
\]
For every base in this same family, any three other generators give an injective map on \(C_y^4\). The growing-arity short-prefix assertion, the estimate (4), and the exact coverage (6) also hold after choosing \(u_0\) accordingly. In particular the four-term injectivity coexists with a one-generator exponent as close to \(1.171162608\ldots\) as prescribed. [Smyth, *Seventy years of Salem numbers*, §2](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey0814.pdf#page=5)

Indeed \(2<q=\tau^5<2+\tau\). Every binary list in base \(q\) is dissociated by its leading position, so \(|A_*|=2^m\) at the radical even when \(k\nmid m\). At the source \(\ln b_u\ge u\ln q-O_\tau(1)\). The digits \(0,1,\tau,1+\tau\) have gaps at most one, giving bounded gaps in the finite sums and extreme endpoints separated by \(\gg_\tau q^u\). In the \(k\) coordinates at width \(ku\), replacing \(\tau\) by \(\tau^{1-r}\) loses at most a factor two per coordinate, by their common shifted sites. Hence \(\ln|A_*+\beta A_*|\ge 5m\ln\tau-O_\tau(k)\). Its upper bound is \(\ln|D_*|\le5m\ln\tau+dk\ln(C(1+5m/k))\). Taking \(u_0\) sufficiently large proves (5) after reduction. In the sieve choose any \(\eta\) strictly between \(\log_2\tau\) and \(1/4\). The last display gives (2) with this \(\eta\) for large \(u_0\), so the four-direction sieve still removes a density-zero set. [Finite gap argument at the Salem root](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#the-exact-transition-at-a-positive-salem-or-pisot-source)

For this example the finite bounds (7) and (8) alone give between 5 and 24 total directions. Indeed \(H=\ln\tau=0.162357612\ldots\), \(I(H)=0.145878417\ldots\), and \(5\ln2/I(H)=23.75770\ldots\). The lower bound follows from \(\ln2/H>4\) by choosing \(\theta\) sufficiently small. The overlapping-mask argument attains **exactly five** on a retained logarithmic family, with independent fair bits and pointwise relative error \(o(1)\). [Five-direction proof](five-directions-give-independent-binary-mixing-at-lehmers-salem-number.md) · [Short powers of one generator](a-certified-collision-bound-at-the-fourth-power-of-lehmers-salem-number.md) · [Orbit classification](the-exact-collision-pattern-in-one-long-orbit-of-generators.md)

## The uniform covering question on one cyclic subgroup

There is also a formulation without referring to a family of slow generators. Fix \(r=5\). Lehmer is equivalent to a universal constant \(S\) such that at every large prime outside a density-zero set, for every \(y\) of order \(N>p^{1/3}\), **at most \(S\) distinct generators of that same order suffice as scalar directions to cover \(\mathbb F_p\) by copies of \(C_y\)**. In this criterion the scalars have no slow-growth requirement.

For the forward implication the finite-field binary growth theorem gives \(|C_y|\ge p^\delta\) for some \(\delta>0\), absorbing a bounded loss from the floor in \(5m\). Write \(G_N\) for the elements of exact order \(N\). For a nontrivial additive character its average over \(G_N\) is \(O(p^{-\gamma})\) for an absolute \(\gamma>0\). To see this, express its unnormalized sum by Möbius inversion over the multiplicative subgroups of orders \(d\mid N\). Use the subgroup exponential sum theorem at \(d\ge p^{1/6}\), and the trivial bound \(p^{1/6}\) on smaller subgroups. The number of divisors is \(p^{o(1)}\) and \(\varphi(N)=N p^{-o(1)}\), uniformly for \(N>p^{1/3}\). These estimates give the stated power saving. [Binary growth theorem](https://arxiv.org/pdf/1810.13363#page=3) · [Bourgain–Glibichuk–Konyagin, subgroup exponential sums](https://doi.org/10.1112/S0024610706022721)

For \(\mu\) uniform on the distinct elements of \(C_y\) and \(z\) uniform on \(G_N\), expansion of the Fourier square gives \(\mathbb E_z|\widehat\mu(z\xi)|^2\le |C_y|^{-1}+O(p^{-\gamma})\) at each \(\xi\ne0\). For \(S\) independent scalars the expected sum of absolute nonconstant Fourier coefficients of the convolution is at most \(p(|C_y|^{-1}+O(p^{-\gamma}))^{S/2}\). It tends to zero for \(S>2/\min(\delta,\gamma)\). The probability of any repeated scalar tends to zero as well, so some distinct choice covers every residue by Fourier inversion. For the reverse implication coverage with \(S\) directions forces \(|C_y|\ge p^{1/S}\). A fixed unit with \(0<H<(\ln2)/S\) instead gives \(|C_y|\le (C rm)^d e^{rmH}<p^{1/S}\) on a positive proportion of primes at a high-order reducing root, as in the split-prime argument. This proves the equivalence. The uniform bound on \(S\) remains open.
