# Where the harmonic deficit of a power list can diverge

Write \(a=\ln(3/2)\) and \(a_J(z)=\ln(|2S_J(z)|/|S_J(z)|)\), where \(S_J\) consists of binary subset sums on the indicated power sites. For a uniform \(m\)-subset of \([0,n)\), write \(\ell_{n,m}(z)=\mathbb E a_J(z)\). The harmonic deficit is
\[
 B_n(z)=\sum_{m=2}^n\frac{am-\ell_{n,m}(z)}{m(m-1)},\qquad B_0=B_1=0.
\]
Throughout, native labels and maxima range over nonzero nontorsion algebraic numbers. Only binary and ternary partitions enter this statistic. At each width the designated split prime \(p_n\) realizes precisely these native values when restricted to marks of order \(>2n^2\). [Single-prime model, (10)](reading-the-logarithmic-measure-from-subset-sums-on-half-the-sites.md#an-equivalent-question-in-one-finite-cyclic-group-per-width)

## Exact averaging over a full power-field drop

If \(t\ge1\), \(\gamma=\beta^t\) and \([\mathbb Q(\beta):\mathbb Q(\gamma)]=t\), let \(L_r=|\{0\le i<n:i\equiv r\bmod t\}|\). Then
\[
                B_n(\beta)=\sum_{0\le r<t}\frac{L_r}{n}B_{L_r}(\gamma).
                                                                         \tag{1}
\]
Indeed, independence of \(1,\beta,\ldots,\beta^{t-1}\) over \(\mathbb Q(\gamma)\) makes each masked gain the sum of the gains on its lanes. Conditioned on the number \(k\) of selected positions in a particular lane of length \(L\), the positions form a uniform \(k\)-subset. The contributions for \(k=0,1\) vanish. For every \(2\le k\le L\), its harmonic coefficient is exactly
\[
 \sum_{m=2}^n\frac{\binom Lk\binom{n-L}{m-k}}{\binom nm m(m-1)}
 =\frac1n\binom Lk\int_0^1 y^{k-2}(1-y)^{L-k}\,dy
 =\frac{L}{n k(k-1)} .
\]
The first equality inserts the beta integral for \(1/[\binom nm m(m-1)]\) and sums over sites outside the lane. In particular (1) is an exact convex average even when \(n\) is not divisible by \(t\).

Call a native label composition-primitive if the greatest common divisor of the positive exponents in its primitive minimal polynomial is one. Its constant coefficient is nonzero. In general let this greatest common divisor be \(t\), so the polynomial is \(Q(Z^t)\) with \(Q\) irreducible, and \(\gamma=\beta^t\) has minimal polynomial \(Q\). Its degree has dropped by the full factor \(t\), and \(Q\) is composition-primitive. Conversely any full drop of order \(t\) gives such a composition by equality of degrees. Applying (1) therefore reduces every deficit exactly to deficits at a primitive label. Using smaller full drops successively terminates because each nontrivial drop strictly lowers the degree. At width \(n\), the maximum over all labels and all widths through \(n\) is exactly the corresponding primitive maximum: the alternatives in (1) have length at most \(\lceil n/t\rceil\). These maxima exist since there are finitely many partitions at each width. In particular every label first reaching a positive threshold at the least possible width, or attaining a strictly new running maximum, is composition-primitive. This claim concerns the least width over all labels. It does not assert that all labels giving a large deficit at later widths are primitive.

## A sharp bound at every nonunit and at large or small conjugate moduli

Put \(f(0)=0,\ f(j)=\ln(2-2^{-j})\) for \(j\ge1\) and \(c_l=2f(l-1)-f(l-2)-f(l)>0\) for \(l\ge2\). At every nonzero algebraic nonunit, and also at every unit having a conjugate of modulus \(\ge2\) or \(\le1/2\),
\[
 B_n(\beta)\le B_n(2)
   =\sum_{l=2}^n c_l\left(\frac1{l-1}-\frac1n\right)
   \ \uparrow\ \sum_{l\ge2}\frac{c_l}{l-1}<\infty.                    \tag{2}
\]
The upper bound is attained among nonunits at every width.

At a nonunit the valuation comparison gives a stride \(s\), fixed for all masks, such that \(a_J(\beta)\) is bounded below by the exact radix expression \(F_s(J)=\sum_I f(|I|)\) on the maximal stride-\(s\) runs \(I\) of \(J\), or all ternary digits are independent. Since \(f(1)=a\), taking second differences gives \(a|J|-F_s(J)=\sum_{l\ge2}c_l N_{l,s}(J)\), where \(N_{l,s}\) counts completely occupied length-\(l\) progressions at stride \(s\). On a uniform \(m\)-subset its mean is \((n-(l-1)s)_+(m)_l/(n)_l\). Here \((m)_l\) is the falling factorial, zero for \(m<l\). Summing its factorial factor against \(1/[m(m-1)]\) gives exactly \(1/[n(l-1)]\) for \(2\le l\le n\), by summing \((m-2)_{l-2}\). The maximal answer is at \(s=1\), where the radix \(2\) realizes equality. Exponential decay \(c_l=O(2^{-l})\) gives the limit. [All-mask valuation comparison (4)](which-power-field-drops-amplify-a-common-cyclic-doubling-test.md#the-exact-worst-nonunit-on-every-mask)

At a conjugate \(z\) of modulus \(r\ge2\) all binary sums are distinct, by the geometric series. On each ordinary consecutive run \([s,s+l)\) read digits from the greatest exponent down and allow any initial string of even digits \(0,2\) followed by all ones. There are \(2^{l+1}-1\) words. Take the greatest differing site \(i\) between two global choices, in a run starting at \(s\), and let \(c\) be the absolute coefficient difference there. If \(c=1\), one string has entered its ones suffix, so all smaller differences in that run are at most one. If \(c=2\), the same upper bound by \(c\) holds. The preceding site \(s-1\), if present in the physical interval, is vacant. Thus the earlier digits outside the run cost at most \(2\sum_{h=0}^{s-2}r^h\le\sum_{h=0}^{s-1}r^h\), with empty sums understood. All terms preceding \(i\) together cost at most \(c\sum_{h=0}^{i-1}r^h<c r^i\). This proves injectivity for the entire run code regardless of the argument of \(z\), yielding \(a_J(\beta)\ge F_1(J)\). At a conjugate inside or on radius \(1/2\), use \(\beta^{-1}\) and reflect \(J\) about the center of the word. The stride-one run expression is unchanged.

## Passing from arbitrary proper drops to a power-stable unit

Call \(\eta\) power-stable if \(\mathbb Q(\eta^k)=\mathbb Q(\eta)\) for every \(k\ge1\). There are absolute constants with the following property. If \(B_n(\beta)\) exceeds a sufficiently large absolute constant, there are a power-stable unit \(\eta\) and an explicitly bounded width \(N\) such that
\[
 B_N(\eta)\ge B_n(\beta)-C,\qquad
 N\le C\,\frac n e\ln(2+n/e).                                        \tag{3}
\]
Here \(e\) is the size of the class of conjugates whose ratio to \(\beta\) is a root of unity, including \(\beta\). The primitive polynomial of \(\eta\) has exponent gcd one. All its conjugate moduli lie strictly between \(1/2\) and \(2\) if the initial deficit is sufficiently large. Thus unbounded deficits over all widths at the designated primes are equivalent to unbounded deficits on this stable unit slice. In contrast to (1), the comparison in (3) changes the source and may increase the physical width.

Here are details including the uniform error used in (3). Let \(b_n\) be the maximum binary dissociated rank on the power list, and \(h=b_n/n\). Then
\[
                           B_n=a\ln(1/h)+O(1).                          \tag{4}
\]
For the upper bound, when \(m\le c b_n\) the mean deficit is \(O(m^2/b_n)\) by the coefficient-two word enumerator and deletion on the uniform mask. Larger \(m\) cost at most \(am\) each. For the lower bound \(\ell_{n,m}\le b_n\ln2\) by the cube face bound; sum at \(m>b_n\), using nonnegative deficits at all smaller \(m\). Summing these two estimates gives (4) with an absolute constant, including bounded \(b_n\). [Finite-mask enumerator, mean deficit and rank cap](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md#how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank)

In the large-deficit case (2) gives a unit, and (4) makes \(h\) small. The universal native rank bound gives \(H=\ln M(\beta)\le Ch\), and the degree \(d\le b_n\), since the first \(\min(d,n)\) sites are independent. Choose \(t\) divisible by all torsion orders among pairwise conjugate ratios. Put \(K=\mathbb Q(\beta^t)\), \(e=[\mathbb Q(\beta):K]\), and \(\eta=N_{\mathbb Q(\beta)/K}(\beta)\). Fibers of the \(t\)-th power map on conjugates have exactly \(e\) members. Distinct conjugates of \(\beta^t\) have nontorsion ratios. Since \(\eta^t=(\beta^t)^e\), each power of \(\eta\) generates \(K\). All conjugates in each norm fiber have the same modulus, so \(\ln M(\eta)=H\), exactly. In particular \(\eta\) is a nontorsion unit of degree \(D=d/e\). The small height bounds every conjugate modulus between \(e^{-H}\) and \(e^H\), using that the product of their moduli is one. [Native rank bound](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Power-stable field norm and exact measure](the-abelian-subfield-needed-to-lose-small-rank-under-stabilization.md#field-and-site-accounting)

Set \(N=\lceil (D/h)\ln(2+D/h)\rceil\). The integral zonotope bound for binary sums at a unit of degree \(D\) gives \(\ln |S_{[0,N)}(\eta)|\le NH+D\ln(CN)\) for \(N\ge D\), with absolute \(C\). Consequently \(b_N(\eta)\ln2\le C'Nh\), and \(D/h\le n/e\). A second application of (4) proves (3). In particular if \(e\) exceeds a sufficiently large multiple of \(\ln(2n)\), a width \(N\le n\) suffices. [Degree and discriminant bound (3)](../../solved-conjectures/research/lehmer-mahler-measure/how-long-the-full-binary-partition-lifts-at-a-slow-prime-multiplier.md#when-the-degree-and-discriminant-remove-the-logarithmic-loss)

One cannot infer that the original source of an unbounded sequence must itself be stable at every large composite stride. For example, **if** Salem units \(\lambda\downarrow1\) exist, take \(\beta=\zeta_3\lambda\) at their real embedding. A Salem unit is power-stable: a Galois automorphism taking one conjugate in a torsion-ratio pair to the unique exterior root would give two conjugates of that exterior modulus. Since \(\mathbb Q(\lambda)\subset\mathbb R\) and \(\lambda^3\) generates it, \(\mathbb Q(\beta)=\mathbb Q(\lambda,\zeta_3)\), and the degree drops by exactly two at all positive multiples of three, however large. Its torsion-ratio classes have size two and ratio a primitive cube root, so its minimal polynomial cannot have a full power composition: any such polynomial has root sets closed under multiplication by a whole nontrivial group of roots of unity. Yet \(\ln M(\beta)=2\ln\lambda\to0\). For each fixed such \(\beta\), the embedding count bounds \(\limsup_n b_n(\beta)/n\) by \(\ln M(\beta)/\ln2\), and (4) gives unbounded deficits along suitable widths. This example is conditional. A uniform bound on the stable unit slice in (3) remains open.

## Uniform errors at a partial power-field drop

Let \(1\le t\le n\) be arbitrary, \(\gamma=\beta^t\), \(e=[\mathbb Q(\beta):\mathbb Q(\gamma)]\) and \(q=\lfloor n/t\rfloor\). Then
\[
 B_q(\gamma)-C\ \le\ B_n(\beta)\
            \le B_q(\gamma)+a\ln(t/e)+C                                  \tag{5}
\]
with an absolute \(C\). In particular a drop by any fixed positive fraction of the full factor \(t\) preserves divergence of the harmonic deficit in both directions, at the actual shorter width. The first \(e\) lanes give \(e\,b_q(\gamma)\le b_n(\beta)\) by linear independence over \(\mathbb Q(\gamma)\). Conversely any dissociated mask at \(\beta\) restricts to dissociated masks in its separate lanes, so \(b_n(\beta)\le t b_{q+1}(\gamma)\). Use \(b_{q+1}\le b_q+1\le 2b_q\), \(tq\le n<2tq\) and (4).

There is an error tending to zero in the near-full case. Set \(\tau=1-e/t\) and \(B_n^*=\sum_r(L_r/n)B_{L_r}(\gamma)\). For \(0<\tau<1\),
\[
             |B_n(\beta)-B_n^*|
       \le C\tau\left[1+\ln\frac1{\tau^2(1-\tau)}\right].               \tag{6}
\]
To prove it, form the direct comparison model in the algebra \(\mathbb Q(\gamma)[Y]/(Y^t-\gamma)\), even if the binomial is reducible. The element \(Y\) is invertible and its first \(t\) powers of exponents \(0,\ldots,t-1\) form a basis over \(\mathbb Q(\gamma)\). Consequently its deficit is exactly \(B_n^*\) by the proof of (1), while evaluation \(Y\mapsto\beta\) gives the true model. The first \(e\) lanes are independent in both models and contain at least \(en/t\) physical sites in total, because the longer lanes come first. Keeping only these lanes gives common support counts. For any mask whose other lanes contain \(s\) selected sites, the losses from the formal model to the true one in the logarithms of the binary and ternary counts are between zero and \(s\ln2,\ s\ln3\), respectively. The logarithmic gains differ by at most \(s\ln3\). On the uniform \(m\)-slice the mean cost is therefore at most \(\tau m\ln3\).

There is a second bound \(Cm^2/b\) on the expected absolute difference, where \(b=b_n(\beta)\). Both deficits are pointwise nonnegative and individually satisfy that upper bound in expectation. Indeed, the formal model has rank at least \(b\) since its word partition refines the true one. The same mean-deficit proof used in (4) applies to the powers of \(Y\): multiplication by \(Y\) is invertible, and integral dilations preserve dissociation in this torsion-free additive group. Those are exactly the properties used for the translated-mask Hölder bound on the compact character group. For \(m>c b\) use the trivial \(am\) bound instead.

The full rank of the formal model is at most \(t b_{q+1}(\gamma)\le2b/(1-\tau)\) by the same lane estimates as in (5). The deterministic cube face bound therefore caps each gain, and hence their absolute difference, by \(C b/(1-\tau)\). Sum the least of \(Cm^2/b,\ C\tau m,\ Cb/(1-\tau)\) against \(1/[m(m-1)]\). The middle range is between \(\tau b\) and \(b/[\tau(1-\tau)]\); outside it the sums cost \(O(\tau)\), also when an endpoint is outside \([2,n]\). This gives (6) even with the expected absolute difference of the gains on each coupled slice inside the sum. In particular its bound is \(O(\tau\ln(\exp(1)/\tau))\) for \(\tau\le1/2\), independently of the widths, ranks and sizes of the deficits.

There is exact agreement on every mask of fewer than \(1/\tau\) sites. The occupied residues then miss at least one cyclic interval of \(t-e\) consecutive residues: each occupied residue meets only \(t-e\) of the \(t\) translates. All occupied lanes consequently fit in \(e\) cyclically consecutive positions. Those powers are independent over \(\mathbb Q(\gamma)\), also across the cyclic boundary by \(\beta^t=\gamma\ne0\). This agreement holds for every digit alphabet.
