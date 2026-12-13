# The conditional collision gain from an additional primitive residue

Fix a native nontorsion algebraic unit \(\alpha\) of degree \(d\) and logarithmic Mahler measure \(0<H\le1\). Select \(L\) distinct maximal ideals from (1) of *Many primitive residues of controlled size and their local ring lifts*, one for each of \(L\ge cX\) different multiplicative periods in \([X,2X]\). Write \(k_i\) for their residue fields and \(\sigma=2XH+d\ln2\). Each \(\ln|k_i|\le\sigma\). At a single physical word width \(m\), put
\[
 b=\min\{L,\lfloor((m-1)H+d\ln m)/\ln(X+1)\rfloor\},\qquad \epsilon=b/L.
\]
By (4) of the same source, any two words whose native values differ agree at at most \(b\) selected residues. At \(m=\lceil Q/\ln2\rceil\) and \(X=\lceil C(AQ+d/H)\rceil\), \(\epsilon\le C_1H\), with \(C_1\) absolute.

Let \(u_*\) be the probability that two independent original fair words agree natively. Start with any deterministic observation of their native values, with agreement probability \(u\). Native agreement implies agreement of all these observations. For each observed-equal, natively different pair, at most an \(\epsilon\) fraction of the fields preserve its equality. Averaging over fields and pairs, some field gives joint agreement probability at most
\[
 u_*+\epsilon(u-u_*).
\]
If this is strictly less than \(u\), the field supplies a new observation. Writing \(E=-\ln u\) and \(D=\ln(u/u_*)\ge0\), the increase of collision entropy after adjoining it is at least
\[
 -\ln\!\left(e^{-D}+\epsilon(1-e^{-D})\right).
\]
In particular, at the original width, \(D\ge\ln(1/H)\) gives a gain at least \(\ln(1/H)-\ln(1+C_1)\). If the starting observation is already faithful at width \(m\), then \(u=u_*\) and every such gain is zero.

One can select the fields successively without replacement. After \(j\) tests, each still-agreeing but natively different pair has spent \(j\) of its at most \(b\) agreements. Averaging over the remaining \(L-j\) fields, some next test multiplies the excess probability above \(u_*\) by at most \((b-j)/(L-j)\) when \(j\le b\) and \(j<L\). Consequently a single nested chain satisfies, for each \(0\le r\le L\),
\[
 u_r\le u_*+(u-u_*)\binom br/\binom Lr
     \le u_*+(u-u_*)\epsilon^r .
\]
The binomial numerator is zero when \(r>b\). Once all remaining agreements are native the rest can be chosen arbitrarily. At \(r=0\) the ratio is one. For \(\epsilon>0\), the tested observations have collision entropy at least \(\min(-\ln u_*, E+r\ln(1/\epsilon))-\ln2\). When \(b=0\), one test is faithful. These estimates require no statistical independence of the residue images.

Distinct maximal ideals are comaximal even when their characteristics coincide. The selected fields' joint observation is realized by one quotient of the native order of log size \(\sum_{i=1}^r\ln|k_i|\le r\sigma\). Every constituent period satisfies \(\varphi(t)>AQ\), so whenever \(r\sigma<Q\) the quotient is smaller than \(e^Q\) and passes that test at every residue field. A preexisting observation realized by a quotient \(U\) can be retained along with these fields at total log size at most \(\ln|U|+r\sigma\), by taking the image of the joint map, or the product when the defining ideals are comaximal. The gain concerns a fixed physical width and requires native entropy that the current observation has yet to recover. An induction at the natural widths still needs to fund the missing sites.
