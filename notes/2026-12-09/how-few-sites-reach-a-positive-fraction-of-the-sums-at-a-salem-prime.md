# How few sites reach a positive fraction of the sums at a Salem prime

Let \(\beta\) be a positive Salem number of degree \(d\), put \(H=\ln\beta\), and suppose \(H\le(\ln2)/3\). For \(J\subset[0,n)\cap\mathbb Z\), let \(S_J\) be the distinct sums of subsets of \(\{\beta^j:j\in J\}\), and write \(S_n\) for the full set. Put \(R=\lfloor(\ln2)/H\rfloor\) and \(s=\lfloor R/3\rfloor\). For any \(0<\eta\le 1/2\) let \(m=\lfloor\eta n\rfloor\). Use the sites \(0,s,2s,\ldots<m\) and \(m,m+R,m+2R,\ldots<n\), omitting the first list if \(m=0\).

There is an absolute constant \(C\) such that for every \(n\ge1\) and every homomorphism \(\pi\) of the additive group of \(\mathbb Z[\beta]\),

\[
 |J|\le (1+4\eta)n/R+2,\qquad
 \frac{|\pi S_J|}{|\pi S_n|}\ge
       \theta:=\exp[-C d\ln(2dR/\eta)].                                  \tag{1}
\]

In particular the same sites work at every prime \(p\) and every root \(x\) of the Salem polynomial in \(\mathbb F_p\), at every word length. The right side is independent of \(p\) and \(n\).

## The two intervals of sites

Write \(u=d-2\) and \(k=\lceil m/s\rceil\). The power \(\gamma=\beta^s\) is Salem of degree \(d\). Indeed each embedding of the power field has \([\mathbb Q(\beta):\mathbb Q(\gamma)]\) extensions, and only one conjugate can map to the expanding real value \(\gamma\). The other conjugates retain their original moduli. Since \(3s\le R\) and \(R+1\le6s\), we have \(2^{1/6}<\gamma\le2^{1/3}\). The degree-uniform binary count at that power implies that the first list of sites supplies at least

\[
             \exp[mH-C_1d\ln(2d)](1+k)^u
\]

distinct sums, allowing \(k=0\) directly. All these sums have real coordinates in \([0,C_2\beta^m)\) with an absolute \(C_2\), by summing the geometric series and using \(\gamma>2^{1/6}\). [Degree-uniform count, (1)](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-uniform-count-for-binary-sums-at-every-width-of-a-small-salem-number.md)

The second list has \(b=\lceil(n-m)/R\rceil\ge1\) sites. Before multiplication by \(\beta^m\), its weights are powers of \(\lambda=\beta^R\le2\). The real subset sums have consecutive gaps at most one. Inductively their translates of \([0,1]\) cover the full interval from zero to \(1+\sum_{j<b}\lambda^j\), since \(\lambda^i\le1+\sum_{j<i}\lambda^j\). Their range is at least \(\lambda^{b-1}\ge\beta^{n-m}/2\). Greedily selecting sums separated by more than \(C_2\) gives at least \(c\beta^{n-m}\) sums, using the gap bound at each selection. After scaling, their translates of the first list have disjoint real intervals. Consequently

\[
                   |S_J|\ge e^{nH-C_3d\ln(2d)}(1+k)^u.                    \tag{2}
\]

The cardinality bound for \(J\) follows from \(R\le5s\) and the two ceiling errors.

## Passing to arbitrary additive images

For finite nonempty sets \(A,B\) in an abelian group, fix a largest fiber of \(\pi\) on \(B\) and one representative for each point of \(\pi A\). The translates of the fiber by these representatives are disjoint in \(A+B\). Therefore

\[
                      \frac{|\pi B|}{|\pi A|}\ge\frac{|B|}{|A+B|}.         \tag{3}
\]

Apply this with \(B=S_J\) and \(A=S_n\). The two real embedding radii for \(A+B\) are at most \(C_4\beta^n/H\) and \(C_4/H\), and the \(u\) real and imaginary neutral coordinates have radius at most \(2n\). In a box with these positive radii \(r_i\), the number of order points is at most \(C_5^d\max(1,\prod_i r_i)\). Indeed split every real interval into \(\lceil4\max(1,(\prod_i r_i)^{1/d})\rceil\) equal cells. Two points in one product cell have difference of absolute algebraic norm less than one, using the factor \(\sqrt2\) for each complex coordinate and counting it twice. Thus they coincide. In particular \(|A+B|\le C_6^d e^{nH}(1+n)^u/H^2\). Since \(m\le sk\) and \(\eta n<m+1\), we have \((1+n)/(1+k)\le 3s/\eta\). Combining (2)–(3) proves (1).

## Counting completions to the same residue

For each \(y\in\pi S_n\), let \(f_y\) be the fraction of the \(2^{n-|J|}\) assignments on the other sites that extend to \(y\) by choosing bits on \(J\). Each such assignment reaches precisely \(|\pi S_J|\) distinct endpoints. Hence

\[
           \frac1{|\pi S_n|}\sum_{y\in\pi S_n} f_y
                    =\frac{|\pi S_J|}{|\pi S_n|}.                         \tag{4}
\]

At least the fraction \(\theta/(2-\theta)\) of the **distinct** endpoints satisfy \(f_y\ge\theta/2\), since \(f_y\le1\). Each has at least \((\theta/2)2^{n-|J|}\) different binary representations. For \(\eta=H\), the exponent in this multiplicity lower bound is at least \(n(\ln2-H-C_7 H^2)-C_8d\ln(2d/H)\). Here \(1/R=H/\ln2+O(H^2)\) throughout the stated range.

The leading density in (1) is necessary. At \(n=\lceil\log_2p\rceil\), reduction of the fixed source preserves all binary sums once \(p\) is large enough, since a nonzero word difference has absolute norm at most \(n^d e^{(n-1)H}<p\). There are arbitrarily large reducing primes, for instance by Schur's theorem. The full native count has logarithm \(nH+u\ln n+O(d\ln(2d))\). Since any \(t\) sites have at most \(2^t\) sums, reaching a fixed positive fraction requires \(t\ge nH/\ln2+u\log_2 n-O_\beta(1)\), where the constant may also depend on the fraction. Thus the infimum asymptotic density of masks reaching a width-independent positive fraction lies between \(H/\ln2\) and \(1/R\), the upper bound following by taking the infimum over fixed \(\eta>0\). Also the total of all endpoint multiplicities is \(2^n\), which gives \(\ln2-H\) as an upper bound on the per-site multiplicity exponent for a fixed positive fraction of endpoints along these faithful reductions.
