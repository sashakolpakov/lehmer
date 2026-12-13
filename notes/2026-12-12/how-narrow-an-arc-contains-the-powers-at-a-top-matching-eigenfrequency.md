# How narrow an arc contains the powers at a top matching eigenfrequency

Let an even width $n$ tend to infinity. At a prime $p>2^n$ reduce a nontorsion algebraic unit of degree $d\le\ln n$ to $x\in\mathbb F_p$. Write $H=\ln M(\alpha)$ and suppose $H\to0$ along this sequence. For a uniform perfect matching $M$ of the positions and a character $\xi$ let $\theta_j=\xi x^j/p\bmod1$ and

```math
 \lambda_M(\xi)=\prod_{ij\in M}g(\theta_i-\theta_j),\qquad
 g(v)=1-t+t\cos(2\pi v),\qquad 0\lt t\le1/2.
```

Fix $t$. At the threshold $\tau=1-\exp(-nH^2/d)$, outside a set of matchings of probability at most $e^{-nH^2}$, all but an $e^{-nH^2}$ fraction of the characters with $\lambda_M(\xi)\ge\tau$ have at least $1-(2+o(1))H/\ln(1/H)$ of their original phases in one arc. Its radius, in circle turns, can be taken to be

```math
 (1+o(1))e^{-nH^2/(2d)}\sqrt{\frac{\ln(1/H)}{2t nH^2}}.
```

In fact the same concentration fraction and exceptional probabilities hold at the threshold $1-\exp(-u)$ for any $u\to\infty$ with $du=o(nH)$, replacing the exponential factor in the radius by $e^{-u/2}$. The matching estimate below applies to every real moment $r>0$ and every deterministic list. [The fixed-source spectral counts and the constant-threshold arc](counting-the-eigenvalues-near-one-for-a-typical-matching-of-powers.md)

## A permanent estimate at arbitrary real moments

Write $L_r(v)=n^{-1}\sum_j g(v-\theta_j)^r$ and $\delta_n=2(1+\ln n)/n$. For every even $n\ge2$ and $r>0$,

```math
 \mathbb E_M\lambda_M^r
 \le \exp\!\left(\frac12\sum_{i=1}^n\ln(L_r(\theta_i)+\delta_n)\right).
 \tag{1}
```

Give the symmetric matrix $K$ zero diagonal and entries $K_{ij}=g(\theta_i-\theta_j)^r$ elsewhere. Its hafnian is the sum of the edge products over matchings. The square of this sum equals the portion of the permanent from permutations with only even cycles. A union of two ordered matchings consists of doubled edges and alternating even cycles. Every cycle of length at least four admits two ways to alternate the ordered matchings and two ways to orient the permutation. Doubled edges give one possibility each, and symmetry preserves the total weight. Positivity yields $`\mathop{\mathrm{haf}}(K)^2\le\mathop{\mathrm{per}}(K)`$. [Alon and Friedland, even-cycle proof](https://arxiv.org/abs/0803.2578)

Round each *directed entry* independently to a zero or one with mean $K_{ij}$. The expected permanent of the resulting matrix equals $`\mathop{\mathrm{per}}(K)`$ by multilinearity. By the Brégman–Minc theorem the rounded permanent is at most the product of $f(b_i)$ over its row sums, with $f(0)=0$ and $f(b)=(b!)^{1/b}$ for $b\ge1$. The row sums are independent. For $1\le b\le n$, integral comparison gives $\ln(b!)\le b\ln b-b+1+\ln b$. As $(1+\ln b)/b\le1$ and $e^y\le1+2y$ on $[0,1]$, we have $e f(b)\le b+2(1+\ln n)$. Taking expectations gives

```math
 \mathop{\mathrm{per}}(K)\le e^{-n}\prod_i
             \left(\sum_{j\ne i}K_{ij}+2(1+\ln n)\right).
```

Midpoint concavity of $\ln x$ on intervals $[2j-2,2j]$ gives $(n-1)!!\ge(n/e)^{n/2}$. Divide the hafnian by this matching count and enlarge each row sum to $nL_r(\theta_i)$ to obtain (1). The bound is independent of the Fourier rank of the kernel. Generalizations of Brégman's inequality to fractional entries also appear in the permanent literature. [Brégman–Minc inequality and its matching application](https://www.ias.edu/sites/default/files/math/csdm/07-08/nalon_the_maximum_number_of_perfect_matchings.pdf) · [Weighted permanent bounds](https://www1.cmc.edu/pages/faculty/MHuber/Research/papers/huber2008a.pdf)

## The common lower count at a moving threshold

Let $u\to\infty$ with $du=O(nH)$, put $\tau=1-e^{-u}$, and write $\Delta_M$ for the fraction of the $p$ characters above this threshold. Uniformly in the matching,

```math
 \ln\Delta_M \ge -(n-1)H-\tfrac12 d u-O(d\ln(2+n)).
 \tag{2}
```

To prove (2) use $L(\xi)=\prod_{j<n}\cos^2(\pi\theta_j)$ and the integer $k=\lceil8n e^u\rceil$. Its moment $\mathbb E_\xi L^k$ is the collision probability of $\sum_{j<n} B_j x^j$ for independent binomial digits $B_j$ of parameters $k,1/2$. With probability at least $1/2$, all digits lie within $\sqrt{k\ln(4n)}$ of $k/2$, by the exponential binomial tail bound and a union bound. Subtract $\lfloor k/2\rfloor$ from each digit. Every centered native endpoint now lies in an embedding box of radii at most $C n\sqrt{k\ln(4n)}\max(1,|\sigma\alpha|^{n-1})$. Subdivide real axes and complex-coordinate planes into intervals and squares of side $1/4$. Distinct algebraic integers cannot occupy a common cell across the embeddings, by the nonzero integral norm of their difference. The number of endpoints in this event, also after reduction and translation, is at most $[C n\sqrt{k\ln(4n)}]^d e^{(n-1)H}$ with an absolute constant. Cauchy–Schwarz on the measure of this event lower bounds the collision probability by one fourth of the reciprocal count.

If $L\ge\exp(-e^{-u}/4)$, then every matching passes the eigenvalue threshold. Indeed $1-\lambda_M\le t\sum_j|1-e^{2\pi i\theta_j}|^2\le-4t\ln L\le e^{-u}$. Everywhere else $L^k\le e^{-2n}$. Subtracting this from the moment proves (2), since $H\to0$, $du=O(nH)$ and $d\ln n=o(n)$. The factor $1/2$ on $du$ comes from concentrating the binomial digits before counting their endpoints.

## The fraction outside one arc

Set $r=nH^2/(-\ln\tau)$ and $\widetilde D=-n^{-1}\sum_i\ln(L_r(\theta_i)+\delta_n)$. Dimitrov's degree bound gives $H\ge(\ln2)/(4d)$. In particular $d\ln n=o(nH^2)$ and $\delta_n=o(H^2)$ in the stated degree range. From (1) and $\tau^{-r}=e^{nH^2}$, the joint fraction over characters and matchings with $\lambda_M(\xi)\ge\tau$ and

```math
 \widetilde D>2H+\frac{du}{n}+8H^2
```

is at most $\exp(-nH-du/2-3nH^2)$. Divide by the lower bound (2) for the top fraction of each matching. Markov's inequality shows that outside matching probability $e^{-nH^2}$ the conditional fraction of these exceptional characters is at most $e^{-nH^2}$ for sufficiently large $n$. [Dimitrov's degree bound](https://arxiv.org/abs/1912.12545)

For every remaining character there is a site $c$ with $L_r(c)+\delta_n\ge e^{-\widetilde D}$. Let $R=\sqrt{\ln(1/H)/(8tr)}$. At circular distance $v$ the kernel satisfies $`g(v)^r\le\exp(-8tr\|v\|^2)`$, so the mass outside the radius-$`R`$ arc about $c$ is at most $(1-e^{-\widetilde D}+\delta_n)/(1-H)=O(H)$. For each site outside the concentric arc of radius $2R$, its $L_r$ is at most this mass plus $H$, hence $L_r+\delta_n\le C H$. Everywhere $-\ln(L_r+\delta_n)\ge-\ln(1+\delta_n)$. Writing $b$ for the fraction outside $2R$ gives

```math
 b\le
 \frac{2H+du/n+8H^2+\ln(1+\delta_n)}{\ln(1/(CH))}.
```

When $du=o(nH)$ this gives the announced $(2+o(1))H/\ln(1/H)$. Also $-\ln(1-e^{-u})\sim e^{-u}$, giving the stated radius. For example $u=nH/[d\ln(1/H)]$ retains the same leading fraction on a finer scale than $u=nH^2/d$. The result describes a necessary feature of a hypothetical sequence with $H\to0$. Whether such units exist remains open.
