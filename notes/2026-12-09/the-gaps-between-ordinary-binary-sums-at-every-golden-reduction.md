# The gaps between ordinary binary sums at every golden reduction

Let \(\phi=(1+\sqrt5)/2\), \(\phi'=-1/\phi\), and \(z^2=z+1\) in \(\mathbb F_p\). Write
\[
 A=S_J(z)=\Big\{\sum_{i=0}^{J-1}\epsilon_i z^i:\epsilon_i\in\{0,1\}\Big\},
 \qquad W=\phi^J,\qquad T=p/W .
\]
Use ordinary integer spacing around \(\mathbb Z/p\mathbb Z\). There are absolute constants \(c,C,C_0>0\) such that the following statements hold at **every** such mark whenever \(C_0\sqrt p\le W\le p/C_0\).

* The longest interval disjoint from \(A\) has length between \(cT\) and \(CT\). In particular \(0,1\in A\) and every integer \(2,\ldots,\lfloor cT\rfloor\) is missing.
* The support splits into clusters of integer diameter at most two. Every gap between consecutive clusters is between \(cT\) and \(CT\), after adjusting the absolute constants. Every cyclic interval \(I\) of length at least \(CT\) consequently satisfies \(|A\cap I|\asymp |I|/T\). In particular \(|A|\asymp W\).
* Consider the reduced rationals with \(b\ge1\) and \(b\max(|a|,b)\le cT\), reduced modulo \(p\) as \(a/b\). In this entire region the only values in \(A\) are \(0,1\), and the only values in \(A-A\) are \(0,\pm1,\pm2\). The region contains \(\gg T\ln T\) distinct field residues. In particular a nonintegral fraction from the region cannot be the displacement between **any** pair of endpoints.

At the natural binary width \(J=\lceil\log_2p\rceil\) the gap length is \(\asymp p^{1-\log_2\phi}\). This happens at multipliers of order greater than \(\sqrt p\) on a positive proportion of every sufficiently large prime dyad. Indeed the golden polynomial splits at a fixed positive fraction of primes and a density-zero exception removes the reductions of order at most \(\sqrt p\). The assertions themselves are pointwise and do not use an order sieve. [Order estimate for fixed units](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

## Which points of the quadratic order have a binary expansion?

For \(x\in\mathbb Z[\phi]\) denote its conjugate by \(x'\). Every actual native binary sum \(U(\phi)\) satisfies
\[
             0\le U(\phi)<\phi W,\qquad -1<U(\phi')<\phi.              \tag{1}
\]
The second interval follows by summing the positive even and negative odd terms of the geometric series separately. Both endpoints are strict for finite words. The following sufficient criterion uses the same open conjugate interval:
\[
 x\in\mathbb Z[\phi],\quad 0\le x<\phi^J,\quad -1<x'<\phi
 \quad\Longrightarrow\quad
 x=\sum_{i<J}\epsilon_i\phi^i,\qquad \epsilon_i\in\{0,1\}.            \tag{2}
\]
To see the starting case, \(0\le x<1\) and \(-1<x'<\phi\) imply \(x=0\). Indeed if \(x=a+b\phi\), then \(b=(x-x')/\sqrt5\) is an integer strictly between \(-1\) and \(1\). For \(x\ge1\) choose \(\epsilon=0\) if \(x'<1/\phi\), and \(\epsilon=1\) otherwise. The new element \((x-\epsilon)/\phi\) is integral, nonnegative and at most \(x/\phi\). Its conjugate is \(-\phi(x'-\epsilon)\). In the first case \(-1<x'<1/\phi\) puts this conjugate in \((-1,\phi)\). In the second case \(1/\phi\le x'<\phi\) does so as well, including equality at the cutoff. Starting with \(x<\phi^J\), \(J\) such divisions, allowing zero digits after reaching zero, therefore suffice. This proves (2) with the stated word length.

## Every sufficiently long interval contains an endpoint

In the two real embeddings the kernel ideal of reduction \(\mathbb Z[\phi]\to\mathbb F_p\), \(\phi\mapsto z\), has covolume \(p\sqrt5\). For each nonzero ideal point \(a\) its integral norm \(aa'\) is divisible by \(p\). For any \(s>0\) scale the two coordinates by \(1/s\) and \(s/p\), respectively. The rescaled lattice has covolume \(\sqrt5\), and every nonzero vector has coordinate product of absolute value at least one. Thus its first Euclidean successive minimum is at least \(\sqrt2\), and Minkowski's second theorem bounds its second one by \(4\sqrt5/(\pi\sqrt2)<3\). Two independent vectors of lengths at most three give covering radius at most three by rounding their real coefficients. This works for every translate of the lattice.

Take \(s=W/64\). For a desired residue \(v\) choose a representative \(a\in\mathbb Z[\phi]\) in its coset centered at \((W/2,300T)\) in the following sense:
\[
       |a-W/2|\le 3W/64,\qquad |a'-300T|\le192T .
\]
Let \(m=\lfloor a'\rfloor\). Then \(0\le m\le 492T\), and \(0\le a'-m<1\). Taking \(C_0\ge1000\) ensures \(0<a-m<W\), since \(W/T=W^2/p\ge C_0^2\). By (2), \(a-m\) has a \(J\)-site binary expansion. Consequently
\[
                    A+\{0,\ldots,\lfloor492T\rfloor\}=\mathbb F_p .    \tag{3}
\]
Thus every cyclic interval of length \(\lfloor492T\rfloor+1\) contains an actual endpoint.

## Rational displacements and the gap at one

Let \(V\) be any difference of two binary words, including a word minus the zero word. If \(bV(z)=a\bmod p\), the integer
\[
                       (bV(\phi)-a)(bV(\phi')-a)
\]
is divisible by \(p\). From (1) we have \(|V(\phi)|<\phi W\) and \(|V(\phi')|<1+\phi\). If \(b\max(|a|,b)\le cT\), then \(|a|\le cT/b\), \(b^2\le cT\), and \(T\le W\). The product has absolute value at most
\[
               (\phi+1)bW\cdot(2+\phi)cT/b < p
\]
for instance at \(c=1/32\). It therefore vanishes already in the quadratic field. Since \(V(\phi)\) is integral and the fraction is reduced, \(b=1\) and \(|a|<1+\phi<3\). All five displacements are attained: \(1\) is a site, and \(1+\phi^2-\phi=2\) is the difference of two actual binary sums for \(J\ge3\). For a single word \(V=U\), any positive nonconstant coefficient makes \(U(\phi)>U(\phi')\) by strict termwise comparison. Thus its only integral endpoints are the two constant words. In particular \(2\) occurs as a displacement and is absent as an endpoint. This proves the claimed gap starting immediately after \(1\).

The rational residues counted here are pairwise distinct. A nonzero determinant of two reduced pairs has magnitude at most \(2(cT)^{3/2}<p\), since \(T\le\sqrt p/C_0\). To count them take \(1\le b\le\sqrt{cT}/2,\ 1\le a\le cT/b\) with \((a,b)=1\). Inclusion–exclusion counts \(cT\varphi(b)/b^2+O(\tau(b))\) numerators at each \(b\). Summing gives \(\gg T\ln T\) from \(\sum_{b\le B}\varphi(b)/b^2=(6/\pi^2)\ln B+O(1)\) and \(\sum_{b\le B}\tau(b)=O(B\ln(2B))\), with bounded \(T\) absorbed by an absolute constant.

Finally form the clusters by joining cyclically successive endpoints at clockwise distance at most two. A sequence of such gaps with total at least three first reaches a total of three or four. That is an excluded integral displacement by the preceding norm bound and \(cT>4\). Each cluster has diameter at most two, and consecutive clusters have spacing greater than \(cT\) and at most \(492T+1\) by (3). The two-sided interval counts follow. The gap and interval estimates also apply at \(-z\), since complementing the odd-indexed bits translates the entire support at \(z\) to the support at \(-z\).

## Three possible lengths before integer rounding

The locations have an explicit description at **every width** \(J\ge1\). Write \(F_0=0,F_1=1,F_{i+2}=F_{i+1}+F_i\), and \(N=F_{J+1}\). Use the representative \(1\le z<p\) and put \(\theta=(z+1/\phi)/p\). On the real circle of circumference \(p\), the Hausdorff distance between \(A\) and
\[
                   \{p\{b\theta\}:0\le b<N\}                           \tag{4}
\]
is at most \(\phi\). In particular the largest spacings of the two sets differ by at most \(2\phi\), including at widths outside the range of (3). The largest spacing is twice the covering radius on this circle.

Indeed the second power-basis coordinate of \(\phi^i\) is \(F_i\). The subset sums of \(F_1,\ldots,F_{J-1}\) fill the whole interval of integers from \(0\) to \(N-1\): each next term is at most one plus the sum of its predecessors. For each such \(b\) the native values \(a+b\phi\) have integer first coordinates \(a\) in \((b/\phi-1,b/\phi+\phi)\) by (1). The constant bit inserts two adjacent integers independently of \(b\). Thus the possible first coordinates at this \(b\) are a block of two or three consecutive integers. Their reduced positions differ from the point of (4) by offsets in \((-1,\phi)\). This proves the Hausdorff assertion. In the separated range of the theorem, different blocks cannot share an endpoint or have circular distance at most \(cT\): the lifted integral difference would give equal second power-basis coordinates. Hence each block constitutes exactly one of the earlier clusters and their order agrees with the order of (4).

There is a number \(D\asymp p/W\) such that, throughout the separated range (increasing \(C_0\) by an absolute constant if necessary), **every spacing between clusters is within three integer sites of one of \(D,\phi D,\phi^2D\)**. In particular at most twelve distinct intercluster spacing sizes and the intracluster spacing one occur. Here \(D\) can be read from the two best directed returns of the rotation in (4).

For details take \(N\ge2\). Among \(1,\ldots,N-1\) choose \(a,b\) minimizing \(\gamma=\{a\theta\}\) and \(\delta=\{-b\theta\}\), respectively. Then \(a+b\ge N\), since otherwise the index \(a+b\) would give a strictly shorter return on one side. The clockwise successor of the point indexed by \(i\) has index \(i+a\) if that index is below \(N\), and \(i-b\) if that index is nonnegative. These cases are disjoint. For the first case a shorter negative-index return \(\{-h\theta\}<\gamma\), \(h\le i\), would make the positive return at \(a+h<N\) shorter than \(\gamma\). The second case follows in the same way with the signs reversed. In the remaining case the successor is \(i+a-b\), with spacing \(\gamma+\delta\) on a circle of circumference one. Indeed any available positive index difference \(h\) is then below \(a\), and \(\gamma<\{h\theta\}<\gamma+\delta\) would make the negative return at \(a-h\) shorter than \(\delta\). The negative-index alternative is excluded by the same argument. The case \(N=2\) uses only the first two rules. There are \(N-a,N-b,a+b-N\) indices in the three cases. Summing the spacings gives \(b\gamma+a\delta=1\).

Now \(\theta\) satisfies the primitive integral quadratic
\[
                p\theta^2+(1-2z)\theta+(z^2-z-1)/p=0 ,
\]
of discriminant five, with conjugate \(\theta'=\theta-\sqrt5/p\). The ratio \(\gamma/\delta=(a\theta-\lfloor a\theta\rfloor)/(\lceil b\theta\rceil-b\theta)\) is a fractional linear transform of determinant \(b\gamma+a\delta=1\). Its quadratic polynomial therefore also has discriminant five, by unimodular substitution in the binary quadratic form. By (3)–(4), \(\gamma\le (492T+1+2\phi)/p<1/\sqrt p\) on increasing \(C_0\). The norm of \(a\theta-\lfloor a\theta\rfloor\) is a nonzero integer multiple of \(1/p\), so its conjugate \(\gamma'=\gamma-a\sqrt5/p<\gamma\) must be negative. The conjugate \(\delta'=\delta+b\sqrt5/p\) is positive. For an integral polynomial \(A_2x^2+B_2x+C_2\) of discriminant five with opposite-sign roots we have \(A_2C_2<0\), so \(A_2C_2=-1\) and \(B_2=\pm1\). The positive root is \(\phi\) or \(1/\phi\). Thus \(D=p\min(\gamma,\delta)\) gives the three unrounded lengths \(D,\phi D,\phi^2D\), taking whichever occur. The largest is comparable to \(p/W\) by the two-sided gap law and (4), so the same holds for \(D\).

The first offset in each block lies in \((-1,\phi-1)\) and the last in \((0,\phi)\), since the block contains at least two consecutive points. The adjustment from a center spacing to the corresponding intercluster spacing consequently lies in \((-1-\phi,\phi-1)\). This interval has length \(2\phi<4\), allowing at most four integers per unrounded length. For example at \(p=7{,}000{,}171\), \(J=23\), the spacings besides one at the roots \(2{,}182{,}092\) and \(4{,}818{,}080\) are respectively
\(\{75,76,122,123,199,200\}\) and \(\{106,107,172,173,280,281\}\), by direct enumeration of the two ordinary binary supports.
