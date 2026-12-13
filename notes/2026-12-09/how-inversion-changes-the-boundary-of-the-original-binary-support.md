# How inversion changes the boundary of the original binary support

Let \(A=S_n(x)=\{\sum_{i<n}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}\) in \(\mathbb F_p\), write \(Y=|A|\) and \(h=(\ln Y)/n\), and suppose \(n\asymp\ln p\) with \(\operatorname{ord}_p(x)\ge n\). For any \(a\in\mathbb F_p\) form the reciprocal set
\[
        T_a=\{x^{n-1}/(z-a):z\in A,\ z\ne a\}.
\]
As \(h\to0\), at every such prime, uniformly in \(a\),
\[
 \frac1{nY}\sum_{j<n}|T_a\cap(T_a+x^j)|=O(h).
 \tag{1}
\]
Thus for all but \(O(\sqrt h)n\) original positions, adding that binary digit to \(T_a\) gives at least \((2-O(\sqrt h))|T_a|\) points. The ordinary support has the opposite edge statistic. Writing \(e_i=|(A+x^i)\setminus A|/Y\), its average escape is at most \(h/(2\ln2)\) by the [binary support cut bound](../../solved-conjectures/research/lehmer-mahler-measure/the-binary-support-itself-is-a-small-cut-in-the-power-cayley-graph.md).

There is also a bound for the product at each specified middle power. For fixed \(0<\delta<1\), every integer \(\delta n\le s\le(2-\delta)n\), all \(a,b\in\mathbb F_p\), and either sign,
\[
  \#\{(z,w)\in A^2:(z-a)(w-b)=\pm x^s\}\ll_\delta hY.
  \tag{2}
\]
These are estimates for the distinct endpoints at the given width. They do not supply a uniform positive lower bound for \(h\).

## Incidences between intervals and their reciprocals

Let \(U,V\subsetneq\mathbb F_p\) have at most \(Y\) elements each, \(Y\ge2\), and let \(u,v\ne0\). Write \(r_u(U)=|(U+u)\setminus U|\). This equals the number of maximal nonempty runs in the cyclic order of step \(u\). There is an absolute \(C\) such that, for \(2\le L<p\) and
\[
                  C\ln(2Y)\ln(2L)<\ln p,\qquad L\le Y,
                  \tag{3}
\]
the number of solutions to \((z-a)(w-b)=\pm uv\) in \(U\times V\) is at most
\[
                  C[\,r_u(U)+r_v(V)+Y/L\,].
                  \tag{4}
\]
Rescale both coordinates and translate their origins so the equation reads \(ZW=1\) and both run steps are one, allowing reversal of the second step for the negative sign. Split each run into consecutive pieces of at most \(L\) entries, and then separate each piece into its three index classes modulo three. There are at most \(3(r_u(U)+Y/L)\) nonempty bins on the first side, and similarly on the second. Two distinct members of the same bin differ by \(3m\), with \(0<|m|\le L\) as ordinary integers, even in a piece that crosses zero.

Form a bipartite multigraph on the bins, one edge for each solution. Each edge is uniquely specified by its first or second field coordinate. We show that this graph has no subgraph of minimum degree four. From a fixed oriented edge of such a subgraph there would be at least \(3^k\) walks taking \(k\) further edges without immediately reversing. Read a walk in the first projective coordinate. At each step the update is a nonzero power of one of the matrices
\[
              U_0=\begin{pmatrix}1&3\\0&1\end{pmatrix},\qquad
              V_0=\begin{pmatrix}1&0\\3&1\end{pmatrix}.
\]
They alternate, with the initial type fixed. Each exponent has magnitude at most \(L\). Distinct walks starting at the given edge have distinct reduced words, since each update and its starting coordinate determine the next edge. The matrices freely generate their group in \(\mathrm{PSL}_2(\mathbb R)\). For the elementary ping-pong proof, nonzero upper powers send \(|Z|<1\) into \(|Z|>1\), and nonzero lower powers send \(|Z|>1\) into \(|Z|<1\). The strict disjoint images of the two boundary points \(\pm1\) also distinguish any nonempty alternating word from the identity.

Fix an end edge and choose one word \(W_0\) reaching it. For every other word \(W\) reaching the same edge, the integral matrix \(W_0^{-1}W\) fixes the starting point modulo \(p\). These ratios commute pairwise over the rationals under (3) with \(k=\lceil 6\ln(2Y)\rceil\). In fact the point stabilizer in \(\mathrm{PGL}_2(\mathbb F_p)\) is conjugate to the affine group, whose commutator subgroup is abelian. For ratios \(g,h\) put \(c=[g,h]\). Then \([c,gcg^{-1}]\) is scalar modulo \(p\). The row-sum norm of each syllable and its inverse is at most \(1+3L\), and the displayed commutator has at most \(40k\) syllables before reduction. Thus its norm is less than \(p/3\) upon increasing \(C\). The off-diagonal entries and difference of diagonal entries must vanish as integers, so the commutator is scalar over \(\mathbb Q\).

In a free group this identity implies \([g,h]=1\). A nonidentity element acts on the Cayley tree by translation on its unique axis. The subgroup preserving that axis is cyclic, since the action is free without edge inversions, so a reversal or a nontrivial pointwise stabilizer is impossible. If \(c\ne1\), commutation with \(gcg^{-1}\) makes \(g\) preserve its axis. Then \(g,c\) lie in the same cyclic group. The identity \(hgh^{-1}=c^{-1}g\) (with \(c=ghg^{-1}h^{-1}\)) makes \(h\) preserve this axis too, since \(g\ne1\) and its conjugate is nontrivial. This forces \(g,h\) to commute, a contradiction.

All the ratios for this end edge therefore lie in one cyclic subgroup. Each has ordinary reduced length at most \(2kL\) in the two free generators. A cyclic subgroup has at most \(4kL+1\) elements of length at most \(2kL\), by cyclic reduction of its generator. There are at most \(Y\) possible end edges. But \(3^k>Y(4kL+1)\) when \(k=\lceil6\ln(2Y)\rceil,\ 2\le L\le Y\). This rules out minimum degree four in every subgraph. Deleting vertices of degree at most three now bounds the total edges by three times the number of bins, proving (4).

## The original prime and all translations

Take \(L=\max(2,\lfloor1/h\rfloor)\). The distinct original powers give \(Y\ge n\), so \(L\le Y\) eventually. Since \(n\asymp\ln p\) and \(h\ln(2/h)\to0\), condition (3) holds. Among the decompositions \(s=i+j\), \(0\le i,j<n\), there are \(\gg_\delta n\) in (2). Some decomposition has \(e_i+e_j\ll_\delta h\) by the binary support cut bound. Apply (4) with \(u=x^i,\ v=x^j,\ U=V=A\).

For (1) fix \(j=n-1-i\) and put \(c=x^i\). If \(x^{n-1}/(z-a)-x^{n-1}/(w-a)=x^j\), then
\[
                        (z-a-c)(w-a+c)=-c^2 .
\]
Each point in \(T_a\cap(T_a+x^j)\) supplies one such pair. In (4) both directions can now be \(c\), so the individual bound is \(O(Y(e_i+1/L))\). Averaging gives (1), including the two extreme indices. In particular the same bound holds after translating \(T_a\) itself.

## Alternating translations and reciprocal translations

The finite lemma separates the two operations on arbitrary small subsets, including those obtained during an iteration. On \(\mathbb P^1(\mathbb F_p)\) let \(I(z)=\kappa/z\) with \(\kappa\ne0\), and let \(u v=\kappa\). For any finite \(B\) of size \(m\), apart from zero and infinity every point supplies a pair for (4) on \(B, I(B)\) in directions \(u,v\). Deleting infinity from either set leaves the translation escape unchanged, since every translation fixes infinity. Thus
\[
        m-2\le C[\,r_u(B)+r_v(I(B))+m/L\,]
\]
under (3). Choose an absolute fixed \(L>4C\). For \(m\ge2L\) and \(m\le p^{c_0}\) with \(c_0>0\) sufficiently small, one of the two escapes is at least \(c_1m\). This gives a quantitative alternative for the *same* set \(B\).

Starting at \(B=\{0\}\), perform the two binary updates of taking a union with its translate by \(u\) and then a union with its image by \(I\circ(z\mapsto z+v)\circ I\). Each pair grows the set by a factor at least \(1+c_2\) until it exceeds \(p^{c_0}\), with absolute constants. Indeed if the first update adds \(d\) points, the escape for the second transformation at the enlarged set is at least its original escape minus \(d\). Below size \(2L\), either the first update adds at least one point or the set is contained in the fixed point \(\{\infty\}\); in the latter case the reciprocal update adds one. The scalars may vary between pairs with \(\kappa\) fixed. Taking \(\kappa=x^{n-1}, u=x^i,v=x^{n-1-i}\) uses the original power directions throughout. This process includes a nonlinear map between its two kinds of updates. The original affine binary word still has only its additive updates.
