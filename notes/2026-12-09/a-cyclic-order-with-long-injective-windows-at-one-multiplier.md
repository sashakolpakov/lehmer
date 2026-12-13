# A cyclic order with long injective windows at one multiplier

Let \(a_i=x^i\), \(0\le i<n\), for any nonzero element \(x\) of a field. A set of sites is dissociated if the binary subset sums on it are all distinct. Write \(r\) for the maximum size of a dissociated set of the \(n\) original sites. There is a cyclic ordering of **all** these sites such that
\[
    \text{every interval of length }\ 
       \max\{1,\lfloor c r/\ln(2n)\rfloor\}
          \ \text{is dissociated}.                                   \tag{1}
\]
Here and below \(c,C>0\) can be taken absolute. Each original site occurs exactly once. This is an existence statement for the specified multiplier. The optimal length is at most \(r\).

In particular fix \(C_0,\kappa>0\), let \(n\le C_0\ln p\) and let \(\operatorname{ord}_p(x)\ge\kappa n\). At every sufficiently large width the cyclic order can be chosen with injective windows of length at least
\[
     c_{C_0,\kappa}\,
       \frac{n}{\ln(2n)}
       \left(\frac{\ln\ln(5n)}{\ln(2n)}\right)^3.                    \tag{2}
\]
Indeed the every-prime dissociated rank bound gives \(r\gg_{C_0} n(\ln\ln(5n)/\ln(2n))^3\) when the order is at least \(n\). Otherwise apply it to the initial \(\operatorname{ord}_p(x)\ge\kappa n\) sites. Equal residues at different labeled sites are allowed throughout (1). [Original rank bound at logarithmic widths](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md#consequences-at-logarithmic-widths)

## Covering all sites by large dissociated classes

Choose a dissociated set of size \(r\), split \([0,n)\) into two consecutive intervals of lengths differing by at most one, and shift the larger selected part to start at zero. This gives a dissociated \(D\subset[0,\lceil n/2\rceil)\) of size \(b\ge r/2\). Every translate restricted to the original interval is still dissociated, since translating exponents multiplies the sums by a nonzero scalar. Independently sample
\[
                     T=\lceil C_1(n/b)\ln(2n)\rceil
\]
uniform integer shifts from \([1-n,n-1]\). Retain a shifted class \((h+D)\cap[0,n)\) when its cardinality is at least \(b/2\).

At every site \(i\), at most \(b\) possible shifts contain it and at least \(b/2\) of these are retained. For \(i\le (n-1)/2\), use \(h=i-j\) with \(j\) in the lower half of the ordered \(D\), including its median when needed. Every member of \(D\) at or above \(j\) then remains inside the original window. For \(i>(n-1)/2\), use the upper half and the members at or below \(j\). Thus with positive probability the number of retained classes containing every site is between one and \(C_2\ln(2n)\), by a binomial upper tail, the probability of zero visits and a union bound. Repetitions are counted with their labels.

Fix such classes. Any subfamily of \(j\) labeled classes has union of size at least \(jb/[2C_2\ln(2n)]\), by the maximum multiplicity bound. Hall's marriage theorem assigns \(\lfloor b/[2C_2\ln(2n)]\rfloor\) private sites to each retained class. Assign every other site to any class containing it. This gives a partition into dissociated classes with the stated minimum size when \(b/\ln(2n)\) is large. When this ratio is bounded, a singleton window proves (1) after reducing the absolute \(c\).

## Connecting two independent classes

If \(A,B\) are disjoint \(m\)-site sets, each separately dissociated, there are \(A'\subset A,B'\subset B\) with \(|A'|=|B'|\ge cm\) and \(A'\cup B'\) dissociated for all sufficiently large \(m\). This applies to arbitrary site lists in an abelian group. For \(S=A\cup B\) let \(Z(t)\) sum \(t^{|\operatorname{supp}W|}\) over signed zero words on \(S\), including the zero word and counting the signs as labels. Then
\[
                  Z(t)\le(1+4t^2)^m,\qquad 0\le t\le1/2.               \tag{3}
\]
On the compact dual integrate the product of \(1+2t\operatorname{Re}\chi(a_i)\). Cauchy–Schwarz separates \(A\) and \(B\). In each integral bound the squared single factor at \(u=\operatorname{Re}\chi(a_i)\) by its affine chord \(1+4t^2+4tu\). The chord is nonnegative on \([-1,1]\), and dissociation makes the integral of its product exactly \((1+4t^2)^m\). This is the two-class case of the [signed generating-function and deletion argument](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md#counting-signed-returns-on-a-prescribed-mask).

Sample each site independently at a fixed small probability \(\theta>0\). Remove whole disjoint nonempty signed zero supports from the sample until its remainder is dissociated. If at least \(s\) sites are removed, their union supports one signed zero word of size at least \(s\). Thus the probability is at most \(2^{-s}Z(2\theta)\le 2^{-s}e^{16m\theta^2}\). Take \(s=\lceil\theta m/4\rceil\) and \(0<\theta<(\ln2)/128\). With probability tending to one each side initially contributes at least \(\theta m/2\) sites and fewer than \(s\) sites are removed altogether. Trim the two surviving portions to equal cardinality. This proves the assertion.

Arrange the partition classes in any cycle. Reserve two disjoint sets of the same size \(m=\lfloor\frac12\min_i|C_i|\rfloor\) in each class, one for each adjacent class. For each boundary apply the preceding two-class result to its two facing reserves. The boundary operations have disjoint inputs. In each class order its sites with the selected incoming portion first, the unused sites next and the selected outgoing portion last. Any window of length at most \(cm\) stays in one class or meets only the two selected portions of a single boundary. In both cases it is dissociated. With only one partition class, any order already works. This proves (1).

More generally, for any labeled abelian list, the optimal cyclic window length is comparable, up to absolute multiplicative constants for growing lengths, to the maximum possible smallest class in a partition into dissociated sets. The construction proves one direction. Conversely partition a successful cyclic order with window length \(L\le n\) into \(\lceil n/L\rceil\) consecutive classes of sizes differing by at most one. Each is dissociated and has size at least \(\lfloor L/2\rfloor\).

For a fixed positive real conjugate of modulus \(R>1\), the partition cost in (1) can sometimes be avoided. If a native algebraic source has any conjugate of modulus \(R>1\), take \(h=\lceil\ln2/\ln R\rceil\). Each single residue class of exponents modulo \(h\) is dissociated, since the largest selected term at that conjugate dominates the sum of all the preceding magnitudes. Its sizes on the full word are \(\lfloor n/h\rfloor,\lceil n/h\rceil\). The same boundary construction gives a layout of width \(\gg n/h\) when \(n/h\) tends to infinity, also at prime reductions whose signed zero partition is faithful. At either root of \(T^2-T-1\) at \(n=\lceil\log_2p\rceil\), faithfulness holds for each sufficiently large prime with such a root by the signed-word norm bound \(n^2\phi^{n-1}<p\). Consequently some layout there has injective windows of length \(c n\). Under a uniformly random ordering the first noninjective window instead has size of order \(\sqrt n\), with an explicit limiting law on the line. [First failure in a random golden order](the-first-noninjective-interval-in-a-random-order-of-binary-powers.md)

The same bound \(\gg n/h\) holds uniformly for all full radicals of this source. Write \(\alpha^b=\beta\), assume \([\mathbb Q(\alpha):\mathbb Q(\beta)]=b\), and define \(R,h\) using a conjugate of \(\beta\). For \(n\ge2bh\) partition the original sites by \(\lfloor i/b\rfloor\bmod h\). Every class has at least \(b\lfloor n/(bh)\rfloor\ge n/(2h)\) sites. The independence of \(1,\alpha,\ldots,\alpha^{b-1}\) over \(\mathbb Q(\beta)\) separates the residues of \(i\) modulo \(b\) in any signed relation. Within each residue the remaining powers of \(\beta\) have exponents in one class modulo \(h\), so the same dominance argument excludes every nonempty signed return. For \(n<2bh\), partition instead into \(\lceil n/b\rceil\le2h\) consecutive intervals of sizes differing by at most one. Each has size at most \(b\) and its sites are independent over \(\mathbb Q(\beta)\), being a common nonzero multiple of an initial part of the power basis. The smallest interval has at least \(\lfloor n/(2h)\rfloor\) sites. Joining the classes proves the bound in both ranges, using singleton windows when \(n/h\) is bounded. All conclusions transfer to every marked prime where each original signed zero lifts. The bound uses the base conjugate of \(\beta\) rather than the smaller modulus \(R^{1/b}\) at the radical. [Explicit Salem layouts near the support limit, (11)](which-shorter-binary-sums-must-require-a-replacement-of-the-entire-interval.md)
