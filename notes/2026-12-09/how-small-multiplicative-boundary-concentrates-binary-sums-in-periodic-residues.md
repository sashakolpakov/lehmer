# How small multiplicative boundary concentrates binary sums in periodic residues

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, and let $R=\mathbb Z[\alpha]$. Write $S_j$ for the binary subset sums of $1,\alpha,\ldots,\alpha^{j-1}$. Fix $m\ge1$, put $A=S_m$, $Y=|A|$, $b=|\alpha A\setminus A|$, and $t=\alpha^m-1$. Reduction modulo $tR$ permits cyclic rotation of the $m$ binary digits. For each residue $c$ let $n_c$ count the **distinct** elements of $A$ in that residue. All statements are finite.

For any $k\ge1$, put $D_k=|S_k|$ and $V_k=|S_k-S_k|$. With $u_+=\max(u,0)$ one has

$$
 \sum_c n_c(1-n_c/D_k)_+\le k b,\qquad
 \sum_c n_c(1-n_c/V_k)_+\le 2k b .
$$

For $k\le d$ the powers are linearly independent over $\mathbb Q$, giving $D_k=2^k$ and $V_k=3^k$. In this range, if $b/Y\le1/(4k)$, at least half of the distinct endpoints lie in residues containing more than $2^{k-1}$ endpoints each. This constrains the sizes of the residues seen by a uniformly chosen endpoint, even when their sizes are very unequal.

## Counting coincidences after rotation

For finite sets of equal size use $\rho(B,C)=|B\mathbin{\triangle} C|/2$. Write $s=1+\cdots+\alpha^{m-1}$. Complementing the bits gives $s-A=A$. The map $x\mapsto s-x$ fixes $A$ as a set and carries $\alpha A$ to $\alpha A-t$, since $(\alpha-1)s=t$. Thus both $x\mapsto\alpha x$ and $x\mapsto\alpha x-t$ move $A$ distance $b$ in $\rho$. A composition of $k$ such bijections has the form $x\mapsto\alpha^k x-t e$ for $e\in S_k$. The triangle inequality gives

$$
  |A\cap(\alpha^k A-t e)|\ge Y-k b .
$$

Choose $e$ uniformly from the distinct elements of $S_k$. In residue $c$, the two sets in the intersection have respectively $u=n_c$ and $v=n_{\alpha^{-k}c}$ available points before intersecting. Each pair of available points determines at most one $e$ since $t\ne0$. The expected contribution is at most $\min(u,v,uv/D_k)$.

For $D>0$ put $f_D(u)=u\min(1,u/D)$. Then

$$
 \min(u,v,uv/D)\le \tfrac12(f_D(u)+f_D(v)).
$$

If both sizes are at most $D$, use $2uv\le u^2+v^2$. If both exceed $D$, use $2\min(u,v)\le u+v$. In the mixed case $u\le D\le v$, use $2u\le u^2/D+D\le u^2/D+v$. Multiplication by $\alpha^k$ permutes the residues. Summing this estimate over $c$ and comparing with $Y-kb$ gives the first inequality.

For the second inequality the two compositions indexed by $e,f\in S_k$ each move $A$ distance at most $kb$. Comparing their images and applying multiplication by $\alpha^{-k}$ gives

$$
  \rho\big(A,A+t\alpha^{-k}(e-f)\big)\le 2k b .
$$

All $V_k$ translations preserve each residue since $\alpha$ is a unit. Each pair of points in the same residue determines at most one translation. The average intersection in residue $c$ is therefore at most $\min(n_c,n_c^2/V_k)$. Summing proves the second inequality.

## What would yield exponential growth

The shared block $\alpha S_{m-1}$ lies in both $S_m$ and $\alpha S_m$, so $b\le |S_m|-|S_{m-1}|$. Fix $k\le d$. If at least an $\eta$ fraction of the endpoints lie in residues of size at most $2^{k-1}$, the first inequality forces $b/Y\ge\eta/(2k)$. If that happens at least $\gamma n$ times for $1\le m\le n$ (using the modulus $\alpha^m-1$ at each width), then

$$
 \ln|S_n|\ge \gamma n\big[-\ln(1-\eta/(2k))\big].
$$

Conversely, along any family with $n\to\infty$ and $\ln|S_n|=o(n)$, for each fixed $k\le d$ throughout the family, the fraction of endpoints in such small residues, averaged over $1\le m\le n$, is $o(1)$. This follows by summing $b/Y\le 1-|S_{m-1}|/|S_m|\le\ln(|S_m|/|S_{m-1}|)$. For every fixed Salem number $1<\beta<\sqrt2$, the fraction in bounded-size classes actually tends to zero, so the sufficient small-residue condition fails on that family. [Single-period obstruction and recovery with two periods](when-two-consecutive-periods-recover-an-ordinary-binary-sum.md) The residue count here is in the native order $R$. To use the growth conclusion at a reducing prime, one needs a comparison of the sizes of the ordinary supports at the two places. When $y^m\ne1$ in $\mathbb F_p$, the ideal $(y^m-1)\mathbb F_p$ is the whole field.

Direct integer checks used $T^2-T-1$, $T^2-2T-1$, $T^3-T-1$, and $T^4-T^3-T^2-T+1$. For each polynomial, each $1\le m\le12$ and each $1\le k\le8$, the binary points were reduced modulo the image of $M^m-I$, where $M$ is multiplication by $T$ on the power basis. Both inequalities held in all 384 parameter triples.
