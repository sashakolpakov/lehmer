# Which zeros of a signed return are visible in every long prefix

Let \(W(z)=\sum_{j\ge0}w_jz^j\), with \(|w_j|\le1\) and \(|w_0|=1\), be a polynomial or a power series. Suppose \(W(\zeta)=0\) with \(0<|\zeta|<1\). Put \(\delta=1-|\zeta|\) and \(U_b(z)=\sum_{j<b}w_jz^j\). There are absolute constants \(c,C>0\) such that, whenever \(b\delta^2\ge C\), some zero \(a_b\) of this particular prefix satisfies
\[
                |a_b-\zeta|\le C\delta\exp(-cb\delta^2).
\]
In particular a prefix with all its zeros on or outside the unit circle must have width \(b\le C/\delta^2\). The width includes any zero digits after the last nonzero coefficient of the prefix. The bounds are uniform over the coefficients in the rest of the word.

## The disk estimate

Rotate the variable to make \(\zeta=1-\delta\) real. Coefficient moduli are preserved. Inside the disk \(|z-1/4|<3/4\), one has \(\operatorname{Re}z>2|z|^2-1\), hence
\[
 |1-z|^2\le 3(1-|z|^2)\le 6(1-|z|).
\]
Use disk coordinates \(w=(4z-1)/3\) and put \(F(w)=(1-z)^2U_b(z)/6\). Then \(|F|\le1\) in the unit disk. The two evaluation points are \(w_0=-1/3\), with \(|F(w_0)|=1/6\), and \(w_1=1-4\delta/3\), with \(1-|w_1|\asymp\delta\). The omitted tail gives
\[
              |F(w_1)|\le \delta(1-\delta)^b/6 .
\]
If \(F(w_1)=0\) the asserted zero is already known.

Factor \(F=BG\), with one Blaschke factor for each interior zero \(v\) counted with multiplicity. The remaining function \(G\) is zero-free in the disk and bounded by one by the maximum principle. Thus \(-\ln|G|\) is nonnegative and harmonic, with value at most \(\ln6\) at \(w_0\). Harnack's inequality bounds its value at \(w_1\) by \(C/\delta\). Write \(t_v(w)=|(w-v)/(1-\bar v w)|\). Since
\[
  1-t_v(w)^2=\frac{(1-|w|^2)(1-|v|^2)}{|1-\bar v w|^2},
\]
summing \(1-t_v(w_0)^2\le -2\ln t_v(w_0)\) gives \(\sum_v(1-|v|^2)\le C\). Those zeros with \(t_v(w_1)\ge1/2\) contribute at most \(C/\delta\) in total to \(-\ln |B(w_1)|\), by the same identity and \(-\ln t\le C(1-t^2)\) on that range.

Every remaining zero has \(1-|v|^2\asymp1-|w_1|^2\asymp\delta\). This follows by writing \(v=(w_1+u)/(1+\bar w_1u)\) with \(|u|<1/2\). There are at most \(C/\delta\) of them. Their total contribution to \(-\ln|F(w_1)|\) is at least \(b\delta-C/\delta\). For \(b\delta^2\) sufficiently large some zero must therefore satisfy \(t_v(w_1)\le\exp(-c b\delta^2)\). The same coordinate formula yields \(|v-w_1|\le C\delta t_v(w_1)\), which gives the claim in the original variable. The factor \((1-z)^2\) has both its zeros on the disk boundary. For related bounds on the number of restricted-coefficient zeros, see [Borwein and Erdélyi](https://doi.org/10.1215/ijm/1256068987).

## Consequence for signed differences of binary sums

Take any nonzero difference of two binary words with the same endpoint at a Salem number \(\beta\). Remove its initial zero digits and normalize the first sign. The difference also vanishes at \(\eta=1/\beta\). With \(H=\ln\beta\) tending to zero, the longest possible initial polynomial having only cyclotomic factors has width \(O(H^{-2})\), independently of the number of those factors. By Dobrowolski's lower bound, \(H^{-2}=o(d)\) along any such sequence of degrees \(d\to\infty\). Reversal gives the same assertion at the other end. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

More precisely, for every integer width \(C/(1-\eta)^2\le b\le d\), the corresponding polynomial of degree less than \(b\) already contains an algebraic unit \(a_b\) strictly inside the unit disk within the stated distance of \(\eta\). The constant and leading nonzero coefficients are signs. Its irreducible factor is different from the minimal polynomial of \(\beta\) by degree, and its Mahler measure is at most \(\sqrt b\) by Jensen and Parseval. This entire interval of prefix lengths is forced at a hypothetical small Salem source. The estimate on the approximating factors' Mahler measures still grows with the width.
