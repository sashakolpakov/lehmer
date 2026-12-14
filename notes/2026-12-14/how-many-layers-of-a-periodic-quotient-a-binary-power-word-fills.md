# How many layers of a periodic quotient a binary power word fills

Let $\alpha$ be a nontorsion algebraic unit, $R=\mathbb Z[\alpha]$, $s\ge1$, $\delta=\alpha^s-1$ and $C=R/\delta R$. For $m\ge0$ let $B_s(m)$ count the distinct values of $\sum_{r<s}c_r\alpha^r$ in $C$ for $`c_r\in\{0,\ldots,m\}`$. Let $Y_{sL}$ count the ordinary binary subset sums of the first $sL$ powers of $\alpha$. Write $Y_{sL}^{(k)}$ for the number of those sums distinguished already in $R/\delta^kR$.

For any integers $0\le u\le v\le L$ one has the finite bound

```math
 Y_{sL}\ \ge\ Y_{sL}^{(2)}\ \ge
 \ B_s(v-u)\, B_s\big(\min\{u(L-u),v(L-v)\}\big).                 \tag{1}
```

In particular, if both digit sets on the right fill $C$, the ordinary binary word fills the **entire** second quotient. Multiplication by $\delta^j$ identifies $C$ with $\delta^jR/\delta^{j+1}R$ because $R$ is a domain and $\delta\ne0$. Thus $|R/\delta^k R|=|C|^k$. The bounds transfer to every prime-field list with the same binary equality partition as the marked unit, including the short lists with an exact native degree test. [Relation-preserving transfer at the original prime](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Counting the first two digits

In row $r$, write the binary polynomial as $f_r(Z)=\sum_{j<L}b_{rj}Z^j$, evaluated at $Z=\alpha^s=1+\delta$ and multiplied by $\alpha^r$. Modulo $\delta^2$ its two coefficients are

```math
 c_r=\sum_{j\lt L}b_{rj},\qquad t_r=\sum_{j\lt L}j b_{rj}.
```

For each prescribed $c$ the possible $t$ form an interval with difference between its endpoints $c(L-c)$. Indeed a $c$-subset written $0\le i_1<\cdots<i_c<L$ has $i_j-(j-1)$ nondecreasing in $[0,L-c]$. Their sum takes every integer from zero to $c(L-c)$ by taking two consecutive values with suitable multiplicities. The cases $c=0,L$ also follow directly.

Choose one vector of counts in $[u,v]^s$ for each distinct first digit in $C$. There are $B_s(v-u)$ choices. Within each such vector all rows independently allow an interval of at least $`1+\min\{u(L-u),v(L-v)\}`$ values of $t_r$, by concavity of $c(L-c)$. Multiplication by $\delta$ therefore gives at least the second factor of (1) distinct lifts for each chosen first digit.

For a rational prime $\ell$, let $b=\deg\gcd(\bar P,T^s-1)$ over $\mathbb F_\ell$, with $P$ the minimal polynomial of $\alpha$. The image of $C$ mod $\ell C$ has power basis $1,\ldots,T^{b-1}$, so $B_s(m)\ge\min(\ell,m+1)^b$. Thus (1) counts both contributions from the same modular gcd, including repeated roots. For $L$ divisible by four, $u=L/4$, $v=3L/4$ and $\ell> L^2$, it gives $Y_{sL}^{(2)}\ge[(1+L/2)(1+3L^2/16)]^b$.

## Any fixed number of digits

For every integer $k\ge1$ there are constants $c_k>0$ and $L_k$ depending only on $k$ such that, for every $L\ge L_k$,

```math
                 Y_{sL}^{(k)}\ \ge
          \ \prod_{j=0}^{k-1} B_s\big(\lfloor c_k L^{j+1}\rfloor\big).       \tag{2}
```

In particular a fixed periodic quotient fills at every fixed depth for all sufficiently long ordinary words. Indeed $1,\ldots,\alpha^{s-1}$ generate $C$ additively, since $\alpha^s=1$ there. Thus $B_s(m)=|C|$ as soon as $m\ge\exp(C)-1$, where $\exp(C)$ is the group exponent. Equation (2) also applies when the unit, the period and the quotient all vary with $L$.

Here is a construction of the needed one-row words. For fixed $j\ge1$ and sufficiently large width $W$, there are binary polynomials on $W$ sites whose differences from one fixed binary word are divisible by $(Z-1)^j$ and whose coefficients at $(Z-1)^j$ range over an integer interval with endpoint difference $\gg_j W^{j+1}$. For $j=0$ the row count itself gives difference $W$.

Take $b=2$ or $3$, put $A=j(j-1)/2$ and let $q=2^j$. At scale $h\ge0$ use the polynomial

```math
 G_{b,h}(Z)=\prod_{i=0}^{j-1}\big(Z^{2^h b^i}-1\big).
```

Its subset exponents are distinct by base-$`b`$ notation. Switching between the binary words supported on its negative and positive coefficients adds $G_{b,h}$. Its first nonzero Taylor coefficient at one has index $j$ and equals $b^Aq^h$. Translating a switch by multiplying by $Z^t$ preserves this coefficient. Put $D_b=1+\sum_{i=0}^{j-1}b^i$. Within $D_b2^h$ sites, the $2^h$ shifts by $0,\ldots,2^h-1$ have disjoint supports, by their residues modulo $2^h$.

Use $q-1$ disjoint copies of this group of switches for each $h=0,\ldots,H$. In units of $b^A$ the attainable digits are all sums $\sum_{h=0}^H d_h q^h$ with $0\le d_h\le(q-1)2^h$. They include every integer from zero to $(q-1)2^H q^H$. Indeed the lower scales allow all standard base-$`q`$ digits, filling $[0,q^H-1]$, and the top scale allows every indicated multiple of $q^H$. The total number of sites used for this $b$ is at most $2(q-1)D_b2^H$.

Take the two constructions on disjoint intervals and choose $H$ maximal with $2(q-1)(D_2+D_3)2^H\le W$. Both yield coefficients $b^A[0,M]$ where $M=(q-1)2^{(j+1)H}\gg_j W^{j+1}$. Their sums fill every integer $z$ in $[6^A,2^A M]$ for large $W$. Choose $0\le v<2^A$ with $3^A v\equiv z\pmod{2^A}$ and put $u=(z-3^Av)/2^A$. Then $0\le u,v\le M$. This produces a full integer interval before taking a residue in $C$.

To prove (2), give each $j=0,\ldots,k-1$ its own subinterval of $\lfloor L/k\rfloor$ sites in each row. For every $j$ select one vector of digit words for each distinct value of its $`j`$th coefficient sum in $C$. This gives the $`j`$th factor on the right of (2) upon reducing $c_k$ if necessary. For any two selections first differing at $j$, the earlier subintervals use identical words. The later differences lie in $\delta^{j+1}R$. The difference on the $`j`$th subinterval is $\delta^j$ times an element nonzero modulo $\delta R$. Hence all selections give distinct binary sums in $R/\delta^kR$.

## Full second quotients in unbounded degree

Let $\phi^2=\phi+1$ with $\phi>1$, take $h=2^m$ for any $m\ge0$, and let $\alpha>0$ satisfy $\alpha^h=\phi$. Its degree is $2h$. At each successive square-root step the previous root has field norm $-1$, by the monic even-degree polynomial $T^{2h}-T^h-1$ at that step. It cannot be a square in its field. Induction from $T^2-T-1$ gives the degree and the asserted polynomial.

Take $s=4h$, $L=3$. The order $R$ is free over $\mathbb Z[\phi]$ with basis $1,\ldots,\alpha^{h-1}$. Here $\delta=\phi^4-1=3\phi+1$, with norm $-5$. Thus $C$ is additively $\mathbb F_5^h$, and the image of $\phi$ in the scalar quotient is $3$. The four sites $r,r+h,r+2h,r+3h$ supply the multiples $1,3,4,2$ of each coordinate. Their binary sums cover that coordinate. Hence $B_s(1)=B_s(2)=5^h$. Taking $u=1,v=2$ in (1) shows that the $12h$ original sites reach every one of the $25^h$ classes modulo $\delta^2R$. Modulo $\delta R$ alone there are $5^h$ classes.

## Size on the factorial schedule

Write $D=\deg P$ and $H=\ln M(P)$. Along the factorial schedule $a=D\lceil\ln D\rceil$, take $s\asymp D$ and $sL\le a$. One periodic quotient has order $|C|=|N(\alpha^s-1)|\le 2^D e^{sH}$. Reading its first $k$ layers can therefore distinguish at most $\exp(k(D\ln2+sH))$ words. For bounded $H$ and $k=o(\ln D)$ this gives $o(a)$ in the logarithm. Moreover, if $H\to0$, then $\ln|C|=o(D)$ uniformly at $s=O(D)$, by the finite Vandermonde bound for cyclic resultants. Even $k=O(\ln D)$ then gives $o(a)$ in the logarithm. Establishing a positive fraction of $a$ in general requires a source of growth beyond these layers at such periods. [Uniform bound for a single cyclic resultant](../../research/lehmer-mahler-measure/degree-uniform-average-of-cyclic-resultants.md#the-period-of-the-first-exponential-count) · [Factorial-width finite test](a-finite-half-rate-threshold-in-factorial-dimension.md)
