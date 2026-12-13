# How many signings of a sparse support can return at the original multiplier

For a finite list in an abelian group with injective doubling, let \(L(S)\) be the number of returning signings of the occupied positions \(S\), with \(L(\varnothing)=1\). One can instead require equal numbers of positive and negative signs throughout by adjoining an integer coordinate one to every site. Given a pair of returning signings, its agreeing and disagreeing sites each return separately with the first signing, by adding and subtracting the two equations. Conversely any such pair of signed parts recovers both signings. Consequently
\[
 L(S)^2=\sum_{U\subset S} L(U)L(S\setminus U),\qquad
 \sum_S L(S)^2t^{|S|}\le Z_n(t)^2,\quad Z_n(t)=\sum_S L(S)t^{|S|}.    \tag{1}
\]
The inequality for \(t\ge0\) drops the disjointness of the two parts. This counts the actual orientations on one observed support. [Two prescribed positive targets for a specified orientation](two-prescribed-positive-targets-count-every-signing-on-a-skew-support.md)

## Two exact moments at every sparse layer

At a positive Salem number \(e^h\), give the original \(n\) powers **any** deterministic site signs. Let \(S\) be a uniform \(m\)-subset, with \(m\) even and \(m/(nh)\to\lambda\in(0,\infty)\) up to rounding in the successive limits of large width at each source and then \(h\to0\). For \(k=1,2\) put
\[
 f_k(\lambda)=\begin{cases}\lambda(1-\ln(\lambda/k)),&0<\lambda\le k,\\
 k,&\lambda\ge k.\end{cases}
\]
For both conventions on balance, uniformly over the site signs,
\[
      -\frac1{nh}\ln\mathbb E_S\left[\left(\frac{L(S)}{2^m}\right)^k\right]
                                    = f_k(\lambda)+o(1),\qquad k=1,2.       \tag{2}
\]
A fixed-ratio formulation takes \(m\) to be a nearest even integer to \(\lambda hn\). Every sufficiently large reducing prime at natural width preserves (2) at each fixed source with \(h<\ln2\), by the signed difference norm. The resulting small-measure Salem limits require a sequence of such sources tending to one.

For the upper bound on the expectation, the unrestricted polynomial at \(t=ch\) has \(\ln Z_n(t)\le nh[(2c-1)_++o(1)]\) for every fixed \(c>0\). Site signing preserves this polynomial, and imposing balance only decreases it. This bound follows also from the [arbitrary-direction Bernoulli estimate (1)](how-often-sparse-binary-digits-can-hit-one-target-with-arbitrary-signs.md): condition the symmetric ternary digits of activity \(t\) on independent fair site signs, leaving Bernoulli occupancy \(2t/(1+2t)\), and multiply their zero probability by \((1+2t)^n\). By (1) and its first-moment counterpart, the expectation in (2) is at most
\[
               \frac{t^{-m} Z_n(t)^k}{\binom nm 2^{km}}.
\]
Take \(c=\max(1/2,\lambda/(2k))\). Using \(m^{-1}\ln\binom nm=1-\ln(\lambda h)+O_\lambda(h)+o_n(1)\) gives the stated bound since \(2^k=2k\) for \(k=1,2\).

For the reverse bound put \(n_0=\min(n,\lfloor m/(kh)\rfloor)\). The chance that \(S\) lies in the first \(n_0\) sites is \(\binom{n_0}m/\binom nm\), whose log is \(m\ln(n_0/n)+O_\lambda(nh^2)+o_n(nh)\). When \(k=2\), sample two independent fair signings of \(S\) by giving its sites a first fair sign and an independent fair color indicating whether the second sign agrees. Extend the colors independently to all of the \(n_0\) positions. Condition on the two colors having sizes within one of \(n_0/2\), and on their occupied sizes being even integers \(m_1,m_2\) within two of \(m/2\). This costs \(O(\ln(n+1))\) in log probability: the first count is a binomial mode, and the second count is hypergeometric within a bounded distance of its mode with both population fractions bounded at fixed \(h,\lambda\). Given the coloring and those sizes, the occupied positions within each color are independent uniform subsets of its positions. For \(k=1\) use a single color with occupied size \(m_1=m\).

Every colored sublist of this interval has fair collision exponent at most \(n_0h+O_\beta(\ln(n+1))\): its binary support is contained in the full signed support, which is a translate of the unsigned support, and the native volume bound applies. In each color require equal numbers of the two first signs (cost \(O(\ln(n+1))\)) and then require a return. By the [finite disjoint-layer inequality (1)](equal-sums-on-every-prescribed-disjoint-sparse-layer.md), independently each of these returns has probability at least \(\exp[-n_0h-O_\beta(\ln(n+1))]\) for sufficiently small fixed \(h\) and then all sufficiently large \(n\). Indeed the occupied size per colored site is \(O_\lambda(h)\), and the occupied size per color is \(\gg_\lambda n_0h\). The two errors in that inequality cost \(\exp(-\Omega(n_0))\) and \(\exp(-\Omega_\lambda(n_0h\ln(1/h)))\). If both colors return with balance, then both original signings return with balance. Combining the costs gives the upper bound \(k n_0h-m\ln(n_0/n)+O_\lambda(nh^2)+O_\beta(\ln(n+1))\) for the negative log. This equals \(nh[f_k(\lambda)+o(1)]\), proving (2).

## When the unsigned support alone admits a return

Choose \(S\) uniformly and give it independent fair signs. Condition on returning; in the balanced convention condition also on balance. The induced law of \(S\) biases it by \(L(S)\). Thus
\[
 \frac1{nh}\ln\mathbb E[L(S)\mid\mathrm{return}]
         =\lambda\ln2+f_1(\lambda)-f_2(\lambda)+o(1).                   \tag{3}
\]
In particular for \(0<\lambda\le1\) the conditional mean is \(\exp(o(m))\). Conditional on this support and on the return, the signing is uniform on its \(L(S)\) choices, so its conditional Shannon entropy is \(o(m)\) as well. Markov's inequality gives conditional probability at most \(\exp[-cm+o(m)]\) of having at least \(\exp(cm)\) orientations, for every fixed \(c>0\).

For an unconditioned \(S\), let \(I_{n,m}=-(nh)^{-1}\ln\Pr(L(S)>0)\). The first moment and Cauchy–Schwarz give
\[
 (f_1(\lambda)-\lambda\ln 2)_++o(1)\ \le I_{n,m}\le\ 2f_1(\lambda)-f_2(\lambda)+o(1).
\]
In particular
\[
 I_{n,m}=\begin{cases}
     \lambda[1-\ln(2\lambda)]+o(1), &0<\lambda\le1,\\
     o(1),&\lambda\ge2.
 \end{cases}                                                          \tag{4}
\]
At \(m\sim nh\) the exponential cost per site of the sparse support is therefore \(1-\ln2\) per occupied position. Giving its sites random signs supplies the remaining \(\ln2\) in the return exponent. The large-layer lower estimate \(\exp(-o(m))\) permits a vanishing proportion of orientable supports. The two inequalities above give bounds in the intermediate range \(1<\lambda<2\).

There is an original-prime consequence without exact partition lifting. Suppose that on a sequence of odd-prime words \(v=E_n/n\to0\), \(nv\gg\ln n\) with \(nv/\ln n\to\infty\), and the unrestricted original signed pressure satisfies \(\ln Z_n(cv)/(nv)\le(2c-1)_++o(1)\) for each fixed \(c>0\). At \(m\sim nv\), the one-color disjoint-layer bound on the full interval uses the observed \(E_n\) directly and gives the one-return lower \(\exp[-nv-o(nv)]\). The coefficient upper bounds at \(t=v/2\) for both moments, together with \(L^2\ge L\), now prove (3)–(4) at \(\lambda=1\), replacing \(h\) by \(v\). For \(m\sim\lambda nv\) with \(\lambda\ge2\), the same one-color lower and the coefficient upper for the second moment at \(t=\lambda v/4\) imply the \(o(1)\) line of (4). Balance may also be imposed, and fixed site signs leave the fair exponent and unrestricted pressure unchanged. These hypotheses hold in particular for the [every-prime marked-source pressure theorem](reading-the-two-lines-of-zeros-without-exact-lifting-at-the-prime.md) whenever the visible real logarithmic modulus is asymptotic to the observed \(v\). Arbitrary extra modular returns consistent with that pressure are allowed.
