# How much ordinary subset growth survives a minimum spacing between ones?

Write $A_{n,k}(y)$ for the sums of ordinary binary words on the first $n$ powers of $y$ in which successive ones are at least $k+1$ sites apart. Let $r_k>1$ solve $r_k^k(r_k-1)=1$, including $r_0=2$. For a real algebraic integer $1<\beta<2$ with Mahler measure $M(\beta)=\beta$,
$$
 \lim_{n\to\infty}\frac{1}{n}\ln |A_{n,k}(\beta)|
       =\min(\ln\beta,\ln r_k).
$$
This holds for each fixed $k$, and the lower bound $|A_{n,k}(\beta)|\ge\min(\beta,r_k)^n$ holds at every finite width. In particular for Lehmer's Salem number, the code has the full ordinary exponential rate through $k=10$ even though collisions still occur. From $k=11$ onwards every admissible word gives a different sum. [Exact distance-cover threshold](which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md)

## Interval coverage for the real base

Read descending powers, normalized so the first digit has weight $\beta^{-1}$. The set of infinite admissible sums is the compact attractor of the two maps
$$
 x\longmapsto\beta^{-1}x,\qquad
 x\longmapsto\beta^{-1}+\beta^{-(k+1)}x.
$$
The two choices at the start are a zero or a one followed by $k$ zeros. The largest possible infinite sum is $U=\beta^{-1}/(1-\beta^{-(k+1)})$. For $\beta\le r_k$ the images of $[0,U]$ meet or overlap since $U\ge1$, and their union is $[0,U]$. Consequently every point of that interval has an admissible expansion: repeatedly choose an inverse branch which stays in the interval, and use that the forward contractions tend to zero. After $n$ digits, the tail lies in $[0,\beta^{-n}U]$. Covering the interval by one such translated tail per distinct prefix sum proves $|A_{n,k}(\beta)|\ge\beta^n$. This uses only real expansion. For $\beta\ge r_k$ both sides of any candidate collision would avoid $1,\ldots,k$; the negative terms, after the leading sign is made positive, have normalized sum strictly less than $\beta^{-1}/(1-\beta^{-(k+1)})\le1$. Hence all admissible words are distinct. Their count is at least $r_k^n$ and has rate $\ln r_k$ by the independent-set recurrence. For $M(\beta)=\beta$ the other upper bound is $(8n)^d\beta^{n-1}$ by conjugate boxes, where $d$ is the degree.

The result transfers unchanged at width $n$ to any prime reduction with $n^d\beta^{n-1}<p$. For a varying source write $H=\ln\beta\downarrow0$ and suppose $d\ln(8n)=o(nH)$. Retaining the full admissible language gives normalized log support tending to one on division by $nH$ whenever $\liminf\ln r_k/H\ge1$. By contrast one fixed admissible mask has at most $1+n/(k+1)$ positions. When $k\sim\ln(1/H)/H$, one fixed mask can supply only $O(nH/\ln(1/H)+1)$ bits. Allowing their locations to vary is responsible for the larger lower bound.

## A spaced set of original powers valid in every signature

Let $\alpha$ be any nontorsion algebraic unit of degree $d$ with $H=\ln M(\alpha)>0$. For $v>0$ put $z=\sqrt{1-e^{-2v}}$ and $I(v)=z\operatorname{arctanh}(z)-v$. A fair binary word of any length $w$ at a unit of log measure $v$ has maximum endpoint probability at most $e^{-w I(v)}$, and $I(v)=v-\tfrac23v^2+O(v^3)$ at zero. [Stable companion estimate and proof](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Choose any odd integer $t\ge k+1$ and any power of two $L\ge t$. At every width there is one explicit periodic mask $J$ with all gaps at least $k+1$ such that the negative logarithm of the largest fair endpoint probability on $J$ is at least
$$
                  \lceil n/L\rceil I(LH).
$$
In particular the admissible support is at least its exponential. To construct $J$, write $m=2^j$ and $b_m=[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]$. At a doubling step the degree index either doubles or stays fixed by the quadratic equation for $\alpha^m$ over the next field. Thus $m/b_m$ doubles or stays fixed, starts at one and tends to infinity since $b_m\le d$. Choose $m$ with $m/b_m=L$, write $b=b_m$, and use the residues $0,t,\ldots,(b-1)t$ modulo $m$. The wrap gap is at least $t$ since $bt\le m$. In an initial interval of length $n=vm+r$, $0\le r<m$, the partial period contains $\min(b,\lceil r/t\rceil)\ge\lceil r/L\rceil$ sites. Thus $|J|\ge\lceil n/L\rceil$.

Since $t$ is odd, $\mathbb Q(\alpha^m,\alpha^t)=\mathbb Q(\alpha)$ by Bézout. Consequently $1,\alpha^t,\ldots,\alpha^{(b-1)t}$ form a basis over $\mathbb Q(\alpha^m)$. The selected residue-class endpoints determine their sum injectively, and the fair digit laws on the lanes are independent. The degree and absolute-height formula gives $\ln M(\alpha^m)=(m/b)H=LH$. Applying the finite peak estimate to each nonempty lane and multiplying proves the bound.

Choose the smallest eligible $t$ and $L$, so that $L\le2(k+2)$. For $H\downarrow0$ and $(k+1)H\to0$, the constructed mask alone has negative log peak at least $(1-o(1))nH$. With $d\ln(8n)=o(nH)$ the conjugate-box upper bound gives the matching limit for min-entropy, fair collision and Shannon entropies, and log support. This applies in every reciprocal signature. It also applies at each prime reduction where $d\ln n+(n-1)H<\ln p$, since every ordinary equality there lifts. For sources where the maximal absolute conjugate log modulus $h$ satisfies $h/H\to1$, the logarithmic window also admits a bound without a real-place assumption. Take $K_h=\max(0,\lceil\ln(2/(e^h-1))/h\rceil)$. By the complex-modulus cover, every word at spacing $1+\max(k,K_h)$ is uniquely represented and hence contributes a different point of $A_{n,k}$. The finite lower bound $r_{\max(k,K_h)}^n$ follows. Since $\ln r_{K_h}\sim h$ as $h\downarrow0$ (substitute into $r^k(r-1)=1$), the normalized log support is bounded below by $(1-o(1))\min(H,\ln r_k)$ per site. A general matching lower bound for the logarithmic window when expansion is distributed over many places remains open. [Complex-modulus certificate](which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md#expanding-modulus-and-separated-residue-classes)
