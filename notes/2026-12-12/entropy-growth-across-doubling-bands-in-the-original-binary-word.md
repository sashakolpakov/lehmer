# Entropy growth across doubling bands in the original binary word

For $x\in\mathbb F_p^\times$ write $X_m=\sum_{i<m}B_i x^i$ with independent fair bits, and $h_m=H(X_m)$ in natural logarithms. For $1\le r\le\min(m,\mathop{\mathrm{ord}}_p x)$ one has
```math
   h_{2m+r-1}-h_m\ \ge\ \frac{\ln r}{2}
       \left(1-\frac{h_m}{\ln p}\right)-O(\ln(2+\ln r)).               \tag{1}
```
If $`\sqrt r\,2^m\le p`$, the stronger lower bound is $(\ln r)/2-O(1)$. All constants are absolute.

In particular take $n=\lceil\log_2 p\rceil$, $\mathop{\mathrm{ord}}_p x\ge n$ and any fixed $0<\epsilon<1/2$. At **every** such prime,
```math
 h_{2n}-h_n\le(1/2-\epsilon)\ln n
 \quad\Longrightarrow\quad
 h_n\ge(2\epsilon-o(1))\ln p,\qquad |S_n(x)|\ge p^{2\epsilon-o(1)} .   \tag{2}
```
Here $S_n(x)$ is the ordinary set of binary endpoints. A bounded doubling gain even implies $h_n/\ln p\to1$. The gain in (2) uses two consecutive independent blocks of the original powers. An existing result bounds the entropy added by a second copy on the same positions. The unweighted incidence argument already gives the triangular lower bound for the support on consecutive positions. The estimates here give gains for the actual endpoint probabilities, which can vary among residues. [Entropy of a second copy](../../solved-conjectures/research/lehmer-mahler-measure/how-much-entropy-a-second-binary-power-sum-adds.md) · [Unweighted incidence bound on consecutive blocks](../../solved-conjectures/research/lehmer-mahler-measure/triangular-growth-factors-for-geometric-subset-sums-in-a-prime-field.md#counting-lines-between-two-sets-of-binary-sums)

## Concentration on a list under a random block placement

Let $N=2m+r-1$. Place the first word on $[0,m)$ and the second on $[j,j+m)$, choosing $j$ uniformly from $m,\ldots,m+r-1$. Fill the other positions of $[0,N)$ with independent fair bits. For every $j$ the resulting endpoint has the same law as $X_N$.

Sample $X_m$ by first choosing a level $`A=\{z:\Pr(X_m=z)>u\}`$ with density $`|A|\,du`$ and then choosing a uniform point in $A$. This gives the desired point masses by integration. Use independent levels $A,B$ for the two words and put $a=|A|$, $b=|B|$, $s=(\ln r)/2$. For every possible placement sample an independent filler value $c_j$ in advance, independently of the two words. After conditioning on the levels and fillers, the chance of landing in a fixed list $C$ of $l\ge1$ residues is the fraction of the $rab$ triples for which $y=x^j z+c_j+a_0$ belongs to $C$, with $a_0\in A$, $z\in B$.

Define
```math
 L_0=\sqrt{rab},\qquad L_1=\min(p,L_0),\qquad
 L=\begin{cases}
 L_1,&b\ge r^{1/4},
 \\ \min(L_1,\max(a,b)),&b\lt r^{1/4}.
 \end{cases}
```
There is an absolute $C_0\ge1$ such that for every list its conditional mass is at most
```math
                   \min\{1,C_0(l/L)^{1/3}\}.                           \tag{3}
```
The trivial bound $l/\max(a,b)$ follows by fixing one of the two independent word choices. This suffices if $b<r^{1/4}$. It suffices generally for $l/L_1\le r^{-3/4}$, since $L_1/\max(a,b)\le\sqrt r$.

If $rab\le p^2$ and $b\ge ra$, use $L_0\le b$ and the trivial bound. Otherwise in this range assume $b\le ra$ and $l\le L_0$. The incidences are those of $B\times C$ with $ra$ distinct lines. For $l\ge b$, Stevens and de Zeeuw's Cartesian incidence bound applies since $b l^2\le(ra)^3$ and $bra\le p^2$. Dividing the resulting estimate by $rab$ bounds the conditional mass by
```math
                      O\left((l/L_0)^{1/2}+1/b\right).
```
When $l<b$, first enlarge $C$ to size $b$. Combine this bound with $l/b$ using $\min(l/b,(b/L_0)^{1/2})\le(l/L_0)^{1/3}$. For $l/L_0\ge r^{-3/4}$ and $b\ge r^{1/4}$ the extra $1/b$ is at most $(l/L_0)^{1/3}$, proving (3). [Stevens and de Zeeuw, Theorem 4](https://arxiv.org/pdf/1609.06284#page=3)

If $rab>p^2$, use the variance bound for incidences in $\mathbb F_p^2$. For any point set $P$, the sum of $(|P\cap\ell|-|P|/p)^2$ over all nonvertical lines is at most $p|P|$. Each point lies on $p$ such lines and each ordered pair of distinct points lies on at most one. Cauchy–Schwarz on the selected lines consequently bounds the conditional mass by $l/p+\sqrt{pl/(rab)}\le l/p+\sqrt{l/p}$. This proves (3) also when $L_1=p$.

## Recovering the entropy carried by the level sizes

Set $W=\ln a$, $W'=\ln b$, $w=\mathbb EW$ and
```math
         \Pi=\mathbb E\big(s+(W+W')/2-\ln p\big)_+ .
```
The argument gives the more precise estimate
```math
           h_N-h_m\ge s-\Pi-O(1)-\ln(1+\Pi).                            \tag{4}
```
First, $\mathbb E(1/b)=\max_z\Pr(X_m=z)\ll m^{-1/2}+p^{-1}$. The identity follows from the level density. For the bound, Fourier inversion and Hölder give $p^{-1}\sum_{h\bmod p}|\cos(\pi h/p)|^m$, since multiplication by each jump permutes the frequencies. Comparing the cosine with a Gaussian proves the estimate. Thus $s\Pr(b<r^{1/4})=O(1)$, using $r\le m,p$. The downward shift $\delta=\ln L_0-\ln L$ is nonnegative and has mean at most $\Pi+O(1)$. Indeed truncation at $p$ costs exactly $\Pi$, and the additional truncation costs at most $s$ when the smaller cutoff is used.

To see what the list bound gives for entropy, take an independent $V$ uniform on $(0,1)$ and the integer $U=\lceil C_0^{-3}L V^3\rceil$. Conditional on $L$ its masses decrease with the integer index, and its cumulative mass through any $l$ is exactly the right side of (3). Its unconditional masses still decrease. Taking for $C$ the $l$ most likely outputs in (3) shows that $U$ majorizes $X_N$ in decreasing mass order. By concavity of Shannon entropy, $h_N\ge H(U)$.

We claim $H(U)\ge\mathbb E\ln L+H(\lfloor\ln L\rfloor)-O(1)$. Conditional on $L$, the differential entropy of $C_0^{-3}L V^3$ is $\ln L+O(1)$, by change of variables. Rounding up cannot lower this entropy because the conditional differential entropy in a unit interval is at most zero. Moreover $\mathbb E|\ln U-\ln L|=O(1)$, by $C_0^{-3}L V^3\le U\le L+1$ and $L\ge1$. An integer random error of mean absolute value $b_0$ has entropy at most $O(1)+\ln(1+b_0)$ by comparison to a two-sided geometric law. Hence $H(\lfloor\ln L\rfloor\mid U)=O(1)$. The chain rule proves the claim.

Write $K=\lfloor W\rfloor$ and $T=\lfloor\ln L\rfloor$. Given $K$, the nested input levels have union of size at most $e^{K+1}$. Hence $h_m\le w+1+H(K)$. The identity $W=2(\ln L+\delta-s)-W'$ shows that $K$ differs from $\lfloor2T-2s-W'\rfloor$ by an integer error of mean absolute value at most $2\mathbb E\delta+O(1)$. The same geometric entropy bound gives $H(K\mid T,W')\le O(1)+\ln(1+\Pi)$. Independence of $K$ and $W'$ now gives $H(T)\ge H(K)-O(1)-\ln(1+\Pi)$. Together with $\mathbb E\ln L=s+w-\mathbb E\delta$ these estimates prove (4).

Since $W,W'\le\ln p$ and $s\le\ln p$, one has $s-\Pi\ge s(1-w/\ln p)$ by the linear lower bound for the concave function $t\mapsto\min(s,\ln p-t)$ on $[0,\ln p]$. Conditioning on the input level gives $w\le h_m$. Also $\Pi\le s$, so (4) implies (1). If $`\sqrt r\,2^m\le p`$, the upper bound $a,b\le2^m$ gives $\Pi=0$.

## The gain on consecutive disjoint bands

The increments $h_{t+1}-h_t$ decrease in $t$. They equal the information about the first bit in a word of width $t+1$, since conditioning on that bit leaves a dilated word of width $t$. Appending another independent weighted bit decreases that information by data processing. Therefore $h_{2m}-h_m\ge m(h_{2m+r-1}-h_m)/(m+r-1)$. For $\mathop{\mathrm{ord}}_p x\ge m$ choose $r=\max(1,\lfloor m/\ln(2m)\rfloor)$. This gives (2) by (1). Before saturation one has the stronger estimate
```math
       h_{2m}-h_m\ge \tfrac12\ln m-\tfrac12\ln\ln(2m)-O(1)
       \qquad\big(2m\le\lceil\log_2p\rceil,
                  \ \mathop{\mathrm{ord}}_p x\ge m\big).
```
Indeed $`\sqrt r\,2^m\le p`$ in this range for sufficiently large $p$. Sum this estimate over the successive widths $m=1,2,4,\ldots$ to obtain, for every $2\le n\le\min(\mathop{\mathrm{ord}}_p x,\lceil\log_2 p\rceil)$,
```math
              h_n\ge\frac{(\ln n)^2}{4\ln2}
                         -O\big(\ln n\,\ln(2+\ln n)\big).
```
This is a finite-field lower bound on the entropy of the fair endpoint distribution itself. The arithmetic lower bound for high-order multipliers grows faster. The new estimate (2) instead identifies a single measurable doubling gain that suffices for a positive exponent at the same prime. When that gain exceeds the displayed threshold, the uniform positive exponent remains unresolved here. [Arithmetic lower bound at logarithmic width](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)

There is a numerical obstruction to iterating these scalar inequalities into a uniform exponent. Put $g(t)=c((\ln(e^2+t))^2-4)$ with $c$ chosen so that $g(1)=\ln2$. The functions $f_p(t)=\min(\ln p,g(t))$ are increasing and concave, start at zero and have $f_p(1)=\ln2$. For large $m$ before the cap, $g(2m)-g(m)=(2c\ln2+o(1))\ln m$ with $2c\ln2>1/2$. Thus the untruncated gain satisfies even $g(2m+r-1)-g(m)\ge(\ln r)/2-O(1)$ for all $r\le m$. When the later value meets the cap, $\ln p-f_p(m)\ge(1-f_p(m)/\ln p)(\ln r)/2$ for $r\le p$. The sharper pre-saturation estimate also holds for these profiles, because $`\sqrt r\,2^m\le p`$ keeps all involved widths at most $3\log_2p$, where $g(3\log_2p)<\ln p$ for large $p$. Yet $f_p(\lceil\log_2 p\rceil)=O((\ln\ln p)^2)$. These numerical profiles show the limitation of the doubling and concavity inequalities alone. Their realization by actual geometric word laws is a separate question.
