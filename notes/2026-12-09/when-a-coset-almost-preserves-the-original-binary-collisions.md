# When a coset almost preserves the original binary collisions

Fix a prime \(p\), a multiplier \(x\in\mathbb F_p^\times\), a width \(n\), and \(1\le m\le n\) dividing \(p-1\). Put \(z=x^m\), let \(\zeta\) have order \(m\), and set \(K=\lceil n/m\rceil\). The length of lane \(j\), consisting of the positions congruent to \(j\bmod m\), is \(k_j\in\{K-1,K\}\) for \(0\le j<m\). Write \(S_k(z)\) and \(B_k(z)\) for the binary and ternary endpoint sets on the first \(k\) powers. Put \(h=|B_K(z)|\le3^K\) and \(d_z=\operatorname{ord}_p(z)\).

A width-\(n\) signed return \(W\) at \(x\) is **split** if every lane returns separately at \(z\). Its failed tests are the indices \(a\in\mathbb Z/m\mathbb Z\) for which \(W(x\zeta^a)\ne0\). Let \(S\) be this set for a single nonsplit return, and write \(s=|S|\). At every prime the following bounds hold:

\[
\begin{aligned}
 m-s+1&\le h^s &&(d_z\ge m),\\
 m&<\sum_{\substack{0\le e\le h\\c_e\ne0}}|eS|
      \le {h+s\choose h} &&(d_z>h),\qquad
 \sum_{e=0}^h c_e X^e=\prod_{u\in B_K(z)}(X-u).
\end{aligned}                                                            \tag{1}
\]

Here \(eS\) is the \(e\)-fold sumset in the additive group of indices, with \(0S=\{0\}\). In particular, for \(m\asymp n\) and \(d_z>3^K\), each nonsplit return fails at least \(\gg_K m^{1/3^K}\) tests. If all its failures lie in an arithmetic progression of \(s_0\) indices, then
\[
                 m<(h+1)+(s_0-1)h(h+1)/2.                                \tag{2}
\]
Thus in this case a nonsplit return requires a progression of length \(\gg_K m\). The order hypotheses hold for all sufficiently large \(p\) at \(n=\lceil\log_2p\rceil\), \(\operatorname{ord}_p(x)>\sqrt p\), and \(m\asymp n\). The bounds use the one marked multiplier and its actual binary sites.

## The finite alphabet of each lane

Write \(W(T)=\sum_{j<m}T^j W_j(T^m)\) and \(b_j=W_j(z)\in B_K(z)\). The Fourier transform on the cyclic group of \(m\) positions of the vector \((x^jb_j)_j\) is exactly \((W(x\zeta^a))_a\), with the positive exponent convention. Fourier inversion over \(\mathbb F_p\) therefore gives
\[
              b_j=\sum_{a\in S}c'_a(x^{-1}\zeta^{-a})^j
                  \quad(0\le j<m)
\]
with all \(c'_a\ne0\). Use this formula to extend \(b_j\) to every nonnegative \(j\). Only the first \(m\) values are assumed to lie in the alphabet. The \(s\) bases are distinct and each has \(m\)th power \(z^{-1}\). If two length-\(s\) windows of the first \(m\) values agreed at distance \(0<t<m\), inversion of their \(s\) by \(s\) Vandermonde matrix would force each active base to have \(t\)th power one. Then \(z^t=1\), impossible when \(d_z\ge m\). Counting the distinct windows proves the first inequality of (1). This argument uses the standard connection between periodic Fourier coefficients and linear recurrences. [Meidl and Winterhof, Theorem 10.4.30](https://research.sabanciuniv.edu/id/eprint/21908/1/HFFchapter10-4.pdf)

Let \(F(X)=\prod_{u\in B_K(z)}(X-u)\). For each \(e\), the frequencies of the exponential polynomial \(b_j^e\) lie in \(\{x^{-e}\zeta^{-v}:v\in eS\}\). For \(0\le e\le h\) these frequency sets are disjoint across different \(e\) when \(d_z>h\), since an equality of frequencies forces \(z^{e-e'}=1\). The top-degree part \(b_j^h\) is nonzero at some \(0\le j<m\), as the return is nonsplit; cancellation within that degree cannot remove every coefficient. Hence \(F(b_j)\) has at least one surviving frequency after collecting equal terms. It vanishes at each \(0\le j<m\). Vandermonde inversion now forces strictly more than \(m\) distinct surviving frequencies. Counting unsigned multisets of \(e\) modes from \(s\) choices and summing through \(h\) proves (1). If \(S\) is contained in an arithmetic progression of length \(s_0\), then \(|eS|\le e(s_0-1)+1\) including wraparound, giving (2). These arguments also work with the smaller alphabet of values actually used by the particular return.

## Exact and measured preservation

Let \(C\) consist of the twists \(a\) for which **every** width-\(n\) return at \(x\) is preserved, and put \(r=|C|\). It contains \(0\). In the \(r\) by \(m\) partial Fourier matrix of these tests, any \(r\) cyclically consecutive columns form a nonsingular matrix, by factoring a diagonal matrix and using Vandermonde. Consequently the scalar endpoint at \(x\) determines all the lane endpoints if the other \(m-r\) endpoints are fixed. In particular, for \(Y_n=|S_n(x)|\),
\[
   \ln Y_n\ \ge\ \frac r m\sum_{j<m}\ln |S_{k_j}(z)|,\qquad
   \ln h\ \le\ \ln 3+\frac {2\ln Y_n}{r}.                               \tag{3}
\]
For the first claim allow only \(r\) consecutive lanes to vary, so their full Cartesian product of endpoints injects, and average over the cyclic start. Each lane contains at least \(\lfloor n/m\rfloor\) sites. The signed alphabet at \(K\) has size at most \(3|S_{\lfloor n/m\rfloor}(z)|^2\), which gives the second claim. Bounds (1)–(2) apply in particular with \(S\) replaced by the complement of \(C\), since it contains every individual failure set.

If \(C\) is the whole coset, Fourier inversion gives an exact direct product of the lane partitions. Conversely if every return splits, the whole coset preserves. In this case, writing \(G_j(y;T)\) for the normalized integral gcd of all signed returns at \(y\) on \(j\) sites and using zero for the empty family, one has
\[
                G_n(x;T)=G_K(z;T^m).                                     \tag{4}
\]
Every return on a lane of maximal length embeds as a full return, and all other lane returns have at most that length. In the Laurent polynomial ring, divisibility by \(G_K(z;T^m)\) of every coordinate and a substituted Bézout identity for the maximal lane give both divisibilities. Normalization removes the Laurent monomials. When the maximal lane has no nonzero return, the split condition leaves none at the full multiplier. In particular (1)–(2) force (4) from sufficiently many preserved tests without estimating a resultant or choosing a lift at \(p\).

The same bounds apply to frequencies tested in probability. For two independent fair binary tapes put \(A=\{W(x)=0\}\), \(E=-\ln\Pr(A)\) and \(E_{\rm lanes}=\sum_{j<m}-\ln\Pr(W_j(z)=0)\). For each actual twist let \(f_a=\Pr(W(x\zeta^a)\ne0\mid A)\). If \(d_z>h\), let \(s_*\) be the smallest positive integer \(s\) with \({h+s\choose h}>m\). Then
\[
          \sum_{a\bmod m} f_a
             \ \ge\ s_*\big(1-e^{-(E_{\rm lanes}-E)}\big).                \tag{5}
\]
The split event implies \(A\), and its unconditional probability is exactly \(e^{-E_{\rm lanes}}\) by independence of physical sites. Count the conditional number of failed tests on a nonsplit return using (1), then average. In particular, if \(E\le m\ln2-t\), the right side is at least \(s_*(1-e^{-t})\) because every nonempty lane has collision cost at least \(\ln2\), by retaining its first fair bit. This detects a growing total failure at each slow mark with \(m\asymp n\), if \(m\mid p-1\). Conversely observing \(\sum_a f_a\le\delta s_*\) for \(0\le\delta<1\) implies \(E\ge E_{\rm lanes}+\ln(1-\delta)\). There is no assumption here on the distribution of the failed tests among individual sampled words.

Finally, exact splitting has a description entirely in terms of the original signed relations. Call a nonempty return primitive if no proper nonempty subset of its terms sums to zero with their given signs. Split any signed return into disjoint primitive subreturns by iteratively removing a minimal one. If all actual collisions split into the \(m\) lanes, a primitive return must occupy a single lane; otherwise one of its nonempty lane parts is a proper zero subsum. Conversely this single-lane condition on all primitive returns makes every return split. Thus, whenever the original list has a nonzero return, the preserving full subcosets at \(x\) are exactly the orders \(m\mid p-1\) dividing **every exponent difference in every primitive return**. This exact index and (1) constrain multiplicative symmetries of a slow mark. A lower bound for scalar growth at multipliers with no such symmetries remains open. [Earlier common-preserver count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md) · [Dyadic-prime estimates for weighted twisted collisions](../../solved-conjectures/research/lehmer-mahler-measure/weighted-binary-collisions-in-multiplicative-cosets-of-a-prime-cycle.md)

## How many tests a typical slow collision preserves

At each sufficiently large prime take the natural width, assume \(\operatorname{ord}_p(x)>\sqrt p\), write \(v=E/n\to0\) and \(L=\ln(1/v)\). Fix any set \(\mathcal M\) of \(M\) distinct nonzero trial multipliers **before sampling the collision**. The set may depend arbitrarily on \(p,x\). For every fixed \(\epsilon>0\), except with conditional probability at most \(\exp(-c_\epsilon E)\),
\[
  |\{y\in\mathcal M:W(y)=0\}|
             \le \sqrt{(2+\epsilon)M E/L}.                               \tag{6}
\]
This is uniform as a probability bound for each chosen set. For \(M\asymp n\) the surviving fraction is \(O(\sqrt{v/\ln(1/v)})\), with no assumption on the multiplicative structure of the tests. In contrast, (1) applies even to individual returns of arbitrarily small probability.

First fix a nonzero integer signed host \(U\) of width \(n\), independent of the sampled \(W\). For \(b\le n/2\), a fixed monic integral unit polynomial of degree at least \(b\) divides an unconditioned \(W\) with probability at most \(c_{\lfloor n/b\rfloor}^{\,b}\), where \(c_t=4^{-t}{2t\choose t}\). Indeed every complete block of \(b\) powers is independent over the rationals in the additive quotient by the polynomial. On its compact character torus the word collision integral is a product of squared cosines. Hölder across the blocks, discarding the remaining sites, reduces it to \(b\) copies of the integral of \(\cos^{2t}\) on the circle. Conditioning on \(A\) costs at most \(e^E\). The log number of integral monic divisors of a trimmed host is \(O(n^{2/3}\ln(2n)+\ln^5(2n))=o(E)\), using the all-prime estimate \(E\gg n(\ln\ln n/\ln n)^3\). For two nonzero trimmed words the excess degree of the modular gcd over their rational gcd is at most \(n\ln n/\ln p\): a maximal-rank minor of their Sylvester matrix has absolute value at most \(n^n\), and each extra unit of nullity modulo \(p\) costs a factor \(p\) in every such minor. These inputs count signed hosts and include repeated factors. [Divisor count, degree comparison and balanced-layer predecessor](which-other-roots-can-share-a-balanced-return-at-every-slow-prime.md#testing-prescribed-factors-on-this-layer)

Choose \(b=\lceil(2+\epsilon/4)E/L\rceil\). Since \(\ln c_t=-\frac12\ln t+O(1)\) and \(\ln(n/b)=L+\ln L+O_\epsilon(1)\), a union bound over the divisors of \(U\) shows that \(\deg\gcd_{\mathbb Q}(U,W)\ge b\) has conditional probability at most \(e^{-c_\epsilon E}\). The excess modular degree is \(O(\ln n)=o(E/L)\). Therefore, uniformly in the nonzero first host, more than \(D=(2+\epsilon/2)E/L\) distinct common nonzero modular roots with a nonzero second word have conditional probability at most \(e^{-c_\epsilon E}\).

Let \(a\) be the conditional probability that \(W\ne0\) and more than \(t=\sqrt{(2+\epsilon)M E/L}\) tests in \(\mathcal M\) pass. If \(a>0\), draw two independent words conditioned further on that event. If \(\pi_y\) is their common single-word success probability at \(y\), their expected number of common passed tests is \(\sum_{y\in\mathcal M}\pi_y^2>t^2/M\) by Cauchy–Schwarz. On the other hand, even after fixing the first word, the uniform host estimate bounds the probability of more than \(D\) common tests by \(e^{-c_\epsilon E}/a\). Two nonzero polynomials have at most \(n\) common roots. Hence \(t^2/M<D+n e^{-c_\epsilon E}/a\), giving \(a\le e^{-c'_\epsilon E}\). The discarded zero word has conditional probability \(2^{-n}e^E\). This proves (6), including for a trial set whose elements are not the roots of any short signed host.
