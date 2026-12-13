# How many nonzero packing targets survive an arbitrary signed mask?

Let \(n=\lceil\log_2 p\rceil\), let \(x\in\mathbb F_p^\times\) have order greater than \(\sqrt p\), and write \(E\) for the negative logarithm of the fair collision probability on its first \(n\) powers. Fix a mask of at least \(\delta n\) of those sites, \(0<\delta\le1\), and prescribe signs on that mask. Write \(V_j\subset\mathbb F_p^\times\) for the nonzero values with \(r\) pairwise disjoint representations of exactly \(j\) sites each, using the prescribed signs.

For every fixed \(r\ge2\), on every sequence with \(h=E/n\to0\) and \(L=\ln(1/h)\),
\[
                  \max_j |V_j|\ \ge\ n^{c_\delta L}                       \tag{1}
\]
with \(c_\delta>0\) independent of \(r\), once \(n\) is sufficiently large depending also on \(r\). Both \(j\) and the representations may depend on the mask. In fact the same bound holds for growing \(r\) when the next even integer \(r_0\ge\max(4,r)\) obeys \(\ln(B_{r_0}r_0^2)\le L/4\). Here \(B_{r_0}\) is the fixed-petal sunflower base. These are all-prime conclusions.

Consequently fix *any* exponent \(A\ge0\). Uniform exponential binary growth at eligible marks is equivalent to the existence of constants \(r\ge2\), \(\delta>0\) such that each sufficiently large eligible mark has some signed \(\delta n\)-site mask with \(|V_j|\le n^A\) at every cardinality. The exceptional residues may vary with the cardinality and with the mark. If uniform growth fails, (1) disproves this condition for every fixed \(A,r,\delta\). In the other direction a uniform linear fair collision exponent supplies a linearly large dissociated mask, by the binary shattering bound; this mask has \(V_j=\varnothing\) for every \(j\). The same equivalence holds for a linear logarithmic support lower bound since that lower bound also forces a linearly large dissociated mask. [Support, collision and dissociated sites](how-many-disjoint-subsets-of-the-same-size-can-have-the-same-sum.md#the-uniform-counting-question)

## Finding a common base for the chosen translates

Let \(M\subset[0,n)\) be the sites of the more frequent sign, of size at least \(\delta n/2\). Write \(\sigma\) for this sign. Choose \(2k\) shifts \(g_i\) independently and uniformly in \([-n+1,n-1]\); put \(D=2n-1\), \(\mu=(\delta/4)^{2k}\). Their common base is
\[
                  J=\{j\in[0,n): j+g_i\in M\text{ for all }i\}.
\]
For every \(j\) and each independent shift, the probability is exactly \(|M|/D\). Thus \(\mathbb E|J|\ge\mu n\), and at least a \(\mu/2\) fraction of all shift tuples have \(|J|\ge\mu n/2\). When the shifts are distinct, put edges between any two elements of \(J\) whose difference is a nonzero \(g_i-g_{i'}\). The graph has maximum degree at most \(2k(2k-1)\), so it contains an independent sublist \(J_0\) of size \(\ge\mu n/[2(1+4k^2)]\). All \(2k\) copies \(J_0+g_i\) then lie in \(M\) and are mutually disjoint.

On the base list \(x^j\), \(j\in J_0\), the fair collision exponent is at most \(E\): multiply by \(x^{g_1}\) to identify it with one actual retained copy. Write \(r_0\) for the least even integer at least \(\max\{4,r\}\), and suppose \(r_0<p\). The [nonzero packing estimate (1)](when-disjoint-positive-representations-can-have-nonzero-sum-at-the-original-prime.md#removing-all-zero-subsums) gives \(r\) disjoint representations of some \(c\ne0\), each of the same size \(b\), provided
\[
          \frac{\mu n}{2(1+4k^2)}>
                    6 B_{r_0}r_0^2(2E+\ln(n+1)).                         \tag{2}
\]
This choice of \(c,b\) is made separately for each shift tuple. Uniting the corresponding representations across the first \(k\) copies gives \(r\) disjoint representations of \(\sigma c\sum_{i\le k}x^{g_i}\), of size \(kb\). The other \(k\) copies give \(\sigma c\sum_{i>k}x^{g_i}\) at the **same** size \(kb\). When both power sums are nonzero their ratio belongs to \(V_{kb}/V_{kb}\). The common unknown \(c\) has canceled.

## How many tuples can give one ratio?

Discard tuples with two equal shifts. Also discard those with a zero nonempty partial sum in either half of the tuple. Given all but one of the shifts involved in such a partial sum, its vanishing determines the last power and hence at most one shift since \(D\le\mathrm{ord}(x)\) for sufficiently large \(p\). These exclusions cost at most \((4k^2+2^{k+1})D^{2k-1}\) tuples.

Write the two complete power sums as \(U,V\). We further discard tuples for which their ratio \(y=U/V\) gives a degenerate relation \(U-yV=0\): some nonempty proper subsum vanishes. On the remaining pure-sum restrictions, such a subsum must use nonempty proper sets of positions in both halves. Indeed its complement also vanishes, and neither the subsum nor its complement can be pure. Write \(U=U_1+U_2,\ V=V_1+V_2\) for this partition. Then \(U_1V_2=U_2V_1\). After all but one shift contributing to \(U_1\) have been fixed, its coefficient \(V_2\) is nonzero. Thus this identity again costs at most \(D^{2k-1}\) tuples per partition. There are at most \(4^k\) such partitions. In particular for an absolute \(C\), if \(C(4^k+k^2)\le\mu D/4\), at least \(\mu D^{2k}/4\) common-base tuples survive all exclusions.

Fix \(y\ne0\). For nondegenerate \(U-yV=0\), first prescribe \(g_1\), then divide by its nonzero term and move it to the other side. The resulting prescribed-sum equation in \(2k-1\) powers is nondegenerate. Each exponent varies over a translated interval of length \(D=O(\ln p)\), with arbitrary nonzero coefficients in the field. The uniform prescribed-sum estimate therefore bounds its number of solutions by \(\exp(C k^5\ln(2k))\). Restoring \(g_1\), this is at most \(D\exp(C k^5\ln(2k))\) shift tuples for that ratio. [Short-interval prescribed-sum bound (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

All surviving ratios belong to the union of at most \(n\) quotient sets \(V_j/V_j\). Under the two finite size conditions above, we have proved
\[
               n\,(\max_j |V_j|)^2
                 \ \ge\ \frac{\mu}{4}\,D^{2k-1}
                                 \exp[-C k^5\ln(2k)].                     \tag{3}
\]
A family need not contain any translates of a prescribed pattern to begin with. Here the pattern is chosen *inside* the intersection made by each individual tuple.

For (1), the every-prime lift gives a marked nontorsion unit of degree at most \(n\) and log Mahler measure \(O(h)\), while \(\ln n=o(E)\) on the slow sequence. Dobrowolski's lower bound gives \(L=O(\ln\ln n)\), uniformly. Take \(k=\lfloor L/[8\ln(4/\delta)]\rfloor\). Then \(\mu\ge e^{-L/4}\), the left side of (2) exceeds its right side eventually even if \(\ln(B_{r_0}r_0^2)\le L/4\), and \((4^k+k^2)/(\mu D)=o(1)\). Also \(k^5\ln(2k)=o(\ln n)\). Substitution in (3) gives \(\ln\max_j|V_j|\ge(k-1-o(1))\ln n\), proving (1). [Every-prime marked lift](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md#keeping-a-marked-nontorsion-factor-at-every-prime) · [Dobrowolski's inequality](https://doi.org/10.4064/aa-34-4-391-401)

The geometric progression is essential to the target count. For the distinct sites \(1,\ldots,n\) in \(\mathbb F_p\) at the same logarithmic width, the fair collision exponent is at most \(\ln(1+n(n+1)/2)\). Every cardinality has at most \(1+n(n+1)/2\) possible sums, even before asking for disjoint representations. On a constant list each cardinality has just one possible sum.
