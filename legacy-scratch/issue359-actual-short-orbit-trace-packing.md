# Arithmetic packing of the folded traces in a short height band

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ whose positive powers all preserve degree. Set $H=\ln M(\alpha)$, and let $I$ consist of $N$ consecutive positive exponents with $iH\le h_+$ throughout. For $\alpha_1,\ldots,\alpha_d$ its roots let $b_a=\alpha_a/\max(1,|\alpha_a|)^2$ and $p_n=\sum_a b_a^n$. For $i\in I$ set
\[
 v_i=(e^{-j/(2d)}p_{ij}/\sqrt j)_{j\ge1},\qquad
 A=2h_++\tfrac12,\qquad
 \Delta=\left[\ln(d+1)-d^{-1}\ln|\operatorname{disc}(P_1)|\right]_+.
\]
For an arbitrary subset of $M$ exponents the Gram operator has norm at most $2d(AM+\Delta)$. In particular,
\[
 \frac1N\sum_{i\in I}\frac{|p_{ij}|^2}{j}
 \le 2 e^{j/d}d(A+\Delta/N)\qquad(j\ge1).
\]
Every unit linear combination of the damped trace coordinates obeys the same bound without the factor $e^{j/d}$. The normalized discriminant term occurs only once, irrespective of the number of exponents.

Indeed if $z,w$ are two nonzero complex numbers and $b(z)=z/\max(1,|z|)^2$, then
\[
 |z-w|\le\max(1,|z|)\max(1,|w|)|1-b(z)\overline{b(w)}|.
\]
For two points in the disk this follows by subtracting the squared moduli. Invert both when both lie outside. With just one outside it is an equality. For $|u|\le1$ and $0<r<1$, squaring gives $|1-u|\le r^{-1/2}|1-ru|$. Let $P_i$ be the minimal polynomial of $\alpha^i$. Distinct $i,l$ give distinct polynomials because $\ln M(P_i)=iH$. Apply both inequalities to each of the $d^2$ pairs of roots of $P_i,P_l$ with $r=e^{-1/d}$. Expanding the damped logarithm gives the real inner product
\[
 \langle v_i,v_l\rangle
 \le d(i+l)H+d/2-\ln|\operatorname{Res}(P_i,P_l)|\le Ad .
\]
For the diagonal, use the same estimate on unequal roots and the discriminant, then add the $d$ diagonal kernel terms, each at most $-\ln(1-e^{-1/d})\le\ln(d+1)$. Since $\mathbb Z[\alpha^i]\subseteq\mathbb Z[\alpha]$ has finite index, $|\operatorname{disc}(P_i)|\ge|\operatorname{disc}(P_1)|$. Thus $\|v_i\|^2\le d(A+\Delta)$. Positive coefficient vectors now give a squared image norm bounded by $d[A\|a\|_1^2+\Delta\|a\|_2^2]$. Splitting a real coefficient vector into its positive and negative parts and using $\|u-v\|^2\le2\|u\|^2+2\|v\|^2$ proves the claimed operator norm. Its Gram matrix is real, so the same estimate holds for complex tests.

If $N$ tends to infinity with $h_+$ fixed, let $t=\lfloor(\log_2 N)/2\rfloor$ and select the $M\asymp\sqrt N$ multiples of $2^t$ in $I$. Their folded-trace energy vectors have
\[
 \|v_i\|^2\ge d\big((t+1)\ln2/2-A\big)
\]
by the earlier-power Frobenius determinant bound (4) and Schur upper bound (8), taking $\rho=e^{-1/(2d)}$ there. For large $N$ normalize $u_i=v_i/\|v_i\|$. Their pairwise inner products are at most $\gamma=A/((t+1)\ln2/2-A)=O_{h_+}(1/\ln N)$. This estimate is one-sided. The same positive and negative splitting as above gives $\|\operatorname{Gram}(u)\|\le2(1+M\gamma)$. For every orthogonal projection $\Pi$ of rank $q$,
\[
 \frac1M\sum_i\|\Pi u_i\|^2\le2q(M^{-1}+\gamma)\ll_{h_+}\frac{q}{\ln N}.
\]
Consequently any $o(\ln N)$ common angular frequency directions capture a vanishing mean fraction of the energy on these powers. The projection may be chosen after inspecting them. No restriction on $\Delta$ is needed in this conclusion, and the original bounded-height exponents are used throughout.

A finite version truncates at $J=\lceil 2d\ln(2+A+\Delta)\rceil$. At radius $e^{-1/(2d)}$ the same diagonal bound as above is at most $d(A+\Delta+\ln2)$, using $-\ln(1-e^{-1/(2d)})\le\ln(2d+1)$. For the original faster radius the squared norm on $j>J$ is therefore at most $d$. Each off-diagonal upper bound increases by at most $d$ after truncation, by Cauchy–Schwarz on the discarded tails. Replacing $A$ by $A+1$ gives the same normalized conclusion for these finite vectors.

The discriminant alone previously controls the squared norm of each vector. Here the distinct-power resultants give the off-diagonal inequality and the bound uniform over a common test subspace. The estimates allow large individual occupancy losses to come from many directions and give no upper bound for the full one-band exponential moment. 
