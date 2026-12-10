# Partitions with a prescribed sum of distinct multiplicities

Yusuke Saito · 10 December 2026 · AI-assisted with OpenAI Codex · Unrefereed research note

[OEIS A403226](https://oeis.org/A403226) · [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Verification program](verify.py) · [Collection](https://github.com/retortpasta/integer-sequence-proofs)

**日本語要約**　異なる重複度の和が指定された整数分割の予想を証明。漸近定数は約0.308202。

## Result

In a partition, list the multiplicities of its part sizes and sum each **different positive multiplicity** once. Let $a(n)$ count the partitions of $2n$ for which this sum is $n$. We prove the asymptotic conjectured in [OEIS A403226](https://oeis.org/A403226), an entry by Vladeta Jovovic dated 4 December 2026.

**Theorem.** With $\gamma$ denoting Euler's constant,

$$
a(n)\sim \frac{\sqrt{\pi}\exp(3(1-\gamma)/2)}{4\,2^{1/4}3^{3/4}}
\frac{\exp(\pi\sqrt{2n/3})}{n^{5/4}}.
$$

The main cost is caused by repeated multiplicities. We first compute this cost under a random partition law, then prove a local estimate to transfer it to an exact coefficient.

## 1. Removing the ones

For a partition $\mu$ let $M_j$ count its parts of size $j$. Write

$$
N=\sum_{j\ge1}jM_j,\qquad L=\sum_{j\ge1}M_j,\qquad
S=\sum_{m\ge1}m\,\mathbf1_{\{R_m>0\}},\qquad
R_m=\#\{j:M_j=m\},\qquad D=L-S.
$$

Thus $D=\sum_{m\ge1}m(R_m-1)_+$, where $x_+=\max(x,0)$. Write $b(n)$ for the number of $\mu$ with $N+D=n$ and $p(n)$ for the ordinary partition function.

Deleting the $h$ ones in a partition counted by $a(n)$ and reducing every remaining part by one gives $\mu$. If $h>0$ already occurs among the positive $M_j$, then $S=n$ and $2n=N+L+h\ge 2S+h>2n$, impossible. Hence $n=S+h$ and $2n=N+L+h$, giving $N+D=n$.

Conversely, when $N+D=n$, take $h=n-S\ge0$ and reverse the operation. The only obstruction is that $h$ is a positive multiplicity already present. Then $n=S+h\le2L$. For each fixed $N,L$, subtracting one from every part and dropping zeros injects these partitions into partitions of $N-L\le n/2$. Consequently

$$
0\le b(n)-a(n)\le(n+1)^2p(\lfloor n/2\rfloor).
$$

By the [Hardy–Ramanujan asymptotic](https://dlmf.nist.gov/27.14.E8), this is exponentially small relative to $p(n)$ in $\sqrt n$.

## 2. The average cost of collisions

For $t>0$ take the $M_j$ independently with

$$
\Pr(M_j=m)=(1-e^{-tj})e^{-tjm},\qquad m=0,1,\ldots.
$$

Only finitely many $M_j$ are positive almost surely, since $\sum_j\Pr(M_j>0)<\infty$. Each partition receives probability proportional to $e^{-tN}$. We will show as $t\downarrow0$ that

$$
t\,\mathbb E D=d_t+o(1),\qquad
d_t=\tfrac12\log(1/t)+\tfrac32(\gamma-1). \tag{1}
$$

Put $p_{jm}=\Pr(M_j=m)$ and $\lambda_m=\sum_jp_{jm}$ for $m\ge1$. Summing two geometric series yields

$$
\lambda_m=\frac1{e^{tm}-1}-\frac1{e^{t(m+1)}-1}
\le \frac1{tm(m+1)}.
$$

The inequality follows by integrating $1/(4\sinh^2(x/2))\le1/x^2$ from $tm$ to $t(m+1)$. Also

$$
g_m=\mathbb E(R_m-1)_+=\lambda_m-1+\prod_j(1-p_{jm}),\qquad
0\le g_m\le\lambda_m^2/2,
$$

the last bound following by counting unordered pairs.

Set $U=t^{-1/2}$. For $m\le U$ the expansion of $1/(e^x-1)-1/x$ at zero, with bounded derivative there, gives $\lambda_m=1/(tm(m+1))+O(t)$ uniformly. Thus

$$
t\sum_{m\le U}m\lambda_m=\tfrac12\log(1/t)+\gamma-1+o(1).
$$

For $m/U\to x\in(0,\infty)$ we have $\lambda_m\to x^{-2}$ and $\max_j p_{jm}\le1/(m+1)$ by maximizing $(1-z)z^m$. Hence $\prod_j(1-p_{jm})\to e^{-1/x^2}$ by the logarithmic expansion, uniformly on compact intervals of positive $x$. Subtracting the preceding partial sum leaves a Riemann sum of mesh $1/U$,

$$
t\sum_{m\ge1}m\big(g_m-\mathbf1_{\{m\le U\}}\lambda_m\big)
\longrightarrow
\int_0^\infty x\big(e^{-1/x^2}-1+\mathbf1_{\{x>1\}}x^{-2}\big)\,dx.
$$

Indeed its summands after division by the mesh are bounded by $x$ below one and $1/(2x^3)$ above one, with $x=m/U$. Substituting $u=x^{-2}$ and integrating by parts on either side of $1$ evaluates the integral as

$$
\frac12\left[-1+\int_0^1\frac{1-e^{-u}}{u}\,du-\int_1^\infty\frac{e^{-u}}u\,du\right]
=\frac{\gamma-1}{2}.
$$

For the last identity integrate $\int_0^\infty e^{-u}\log u\,du=\Gamma'(1)=-\gamma$ by parts with a lower cutoff tending to zero. This proves (1).

## 3. Exponential weights concentrate

Write $W=e^{-tD}$ and $A=e^{-d_t}$. We claim

$$
\mathbb E(W-A)^2=o(A^2). \tag{2}
$$

Truncate the defining sum for $D$ to $m\le B=\lfloor t^{-2/3}\rfloor$, calling the result $D_B$. The pair bound gives $t\,\mathbb E(D-D_B)=O(1/(tB^2))=o(1)$.

For $s=1,2$, expose the independent coordinates one by one in the Doob martingale of $tD_B$. A coordinate value $m$ in place of zero changes $tD_B$ by a number in $[0,tm\mathbf1_{\{m\le B\}}]$. Averaging over the future preserves these bounds. The centered increment $\Delta_j$ therefore has absolute value at most $tB$, and its conditional second moment is at most $v_j=t^2\sum_{m\le B}m^2p_{jm}$, by comparing with the value at zero. Taylor's formula on a bounded interval gives

$$
\mathbb E(e^{-s\Delta_j}\mid M_1,\ldots,M_{j-1})\le \exp(C_s v_j),
\qquad \sum_j v_j=O(tB)=o(1).
$$

Iteration proves $\mathbb E e^{-stD_B}\le e^{-st\mathbb ED_B+o(1)}$. One may first use finitely many coordinates and then pass to the limit by monotone convergence for the means and bounded convergence for the negative exponentials. By Jensen's inequality and $D_B\le D$,

$$
e^{-st\mathbb ED}\le\mathbb EW^s\le \mathbb E e^{-stD_B}=A^s(1+o(1)),
$$

where the equality for the upper endpoint also follows by Jensen. This proves (2).

## 4. A local estimate at a single integer

Now fix $t=\pi/\sqrt{6n}$. We will prove

$$
\mathbb E[W\mathbf1_{\{N+D=n\}}]
=A\big(\Pr(N=n)+o(t^{3/2})\big). \tag{3}
$$

The indicator is essential here. Mean concentration by itself does not give an estimate at a particular integer.

### Conditional Bernoulli variables

Let $I$ consist of the integers in $[1/t,2/t]$. Reveal all coordinates outside $I$. Inside $I$, reveal which $M_j$ are in $\{0,1\}$ and reveal the values of all others. Denote this information by $\mathcal F$ and let $J\subseteq I$ be the indices still unrevealed. Independently for each $j\in I$, membership in $J$ has probability $1-e^{-2tj}$, bounded away from zero. Given $\mathcal F$, the remaining $X_j=M_j$ for $j\in J$ are independent Bernoulli variables with probabilities $u_j=1/(1+e^{tj})$.

Let $G$ be the event that at least one coordinate in $[3/t,4/t]$ is one. Independence gives $\Pr(G^c)\le e^{-c/t}$ for some $c>0$. On $G$,

$$
N=N_0+\sum_{j\in J}jX_j,\qquad
D=H+\sum_{j\in J}X_j,
$$

where $N_0,H$ are the values with the remaining variables set to zero. Indeed multiplicity one already occurs, so each extra occurrence increases $D$ by one. Always $0\le H\le L$. The geometric laws give $\|L\|_2=O(t^{-1}\log(1/t))$, since $\mathbb E L=\sum_j1/(e^{tj}-1)=O(t^{-1}\log(1/t))$ by splitting at $1/t$, and $\mathrm{Var}(L)\le\sum_j1/(tj)^2$.

Define $Z=\mathbb E(W\mid\mathcal F)$. On $G$, weighting the conditional law by $W/Z$ changes each $u_j$ to $u'_j=1/(1+e^{t(j+1)})$. Let $P_1$ denote the conditional probability that

$$
N_0+H+\sum_{j\in J}(j+1)X_j=n
$$

under probabilities $u'_j$, and $P_0$ the conditional probability of $N=n$ under $u_j$. These two formulas define $P_0,P_1$ also off $G$. On $G$ the weighted conditional probability in (3) is exactly $ZP_1$.

### Uniform estimates after averaging over the reserved indices

We establish

$$
\|P_1\|_2=O(t^{3/2}),\qquad
\mathbb E|P_1-P_0|=O(t^2\log(1/t)). \tag{4}
$$

For $-\pi\le v\le\pi$ write $f_j=1+u_j(e^{ijv}-1)$, $g_j=1+u'_j(e^{i(j+1)v}-1)$. A product $Q$ using $g_j$ for $j\in J$ up to a deterministic cutoff and $f_j$ thereafter, with at most one fixed index omitted, satisfies

$$
\|Q\|_2\le C\exp\left[-c\min\{v^2/t^3,1/t\}\right]=:B_t(v).
$$

Here the norm averages over the revealed information. To prove the estimate, use $|1+p(e^{iw}-1)|^2=1-4p(1-p)\sin^2(w/2)$, the uniform bounds away from zero and one on $u_j,u'_j$, and independence of membership in $J$. The resulting product is bounded by an exponential of a negative constant times $\sum_{j\in I}\sin^2((j+\epsilon_j)v/2)$, up to a constant for the omission, where $\epsilon_j\in\{0,1\}$. For $|v|\le t/2$, the sum is $\gg v^2/t^3$ by the small-angle bound. For $t/2\le |v|\le 20t$, multiplying the sum by $t$ gives uniformly a Riemann sum for $\int_1^2\sin^2(xv/(2t))\,dx$, whose minimum in that compact frequency range is positive. For $20t\le|v|\le\pi$, sum the cosines by a geometric series on each block. Before omitting one term, the sine-square sum is at least $|I|/2-\pi/|v|$, which is $\gg1/t$. One omitted term costs at most one, which the prefactor absorbs. This proves the bound for the stated block products.

By Fourier inversion for integer-valued variables, the triangle inequality in $L^2$ gives $\|P_1\|_2\le(2\pi)^{-1}\int B_t(v)\,dv=O(t^{3/2})$. To compare the two probabilities, remove their common phase $e^{i(N_0-n)v}$. The remaining integrands are $e^{iHv}\prod g_j$ and $\prod f_j$. Changing the phase costs at most $|v|\|H\|_2B_t(v)$ in expectation by Cauchy–Schwarz. Telescope the products in increasing index order. Each difference is bounded by

$$
|g_j-f_j|\le |v|+|u'_j-u_j|j|v|\le C|v|,
$$

since $|u'_j-u_j|=O(t)$. The other factors are exactly the block products above. Summing over $I$ and using $\int |v|B_t(v)\,dv=O(t^3)$ proves the second bound in (4).

### Removing the conditioning

By (2), $\|Z-A\|_2=o(A)$ by conditional Jensen. Cauchy–Schwarz and (4) give

$$
\mathbb E[ZP_1]=A\,\mathbb E P_0+o(A t^{3/2}).
$$

Replacing the left side by the left side of (3) costs at most $2\Pr(G^c)$, which is negligible, and $\mathbb EP_0=\Pr(N=n)$. This proves (3).

## 5. Extracting the constant

For completeness $\Pr(N=n)\gg t^{3/2}$. Indeed, for $K=\pi\sqrt{2/3}$ the Hardy–Ramanujan estimate bounds

$$
\frac{p(k)e^{-tk}}{p(n)e^{-tn}}
\le C\frac{n}{k+1}\exp\{-t(\sqrt{k}-\sqrt n)^2\},
$$

using $K=2t\sqrt n$. The sum for $n/2\le k\le 2n$ is $O(t^{-3/2})$ by a Gaussian comparison in $k-n$. The two tails are exponentially small up to polynomial factors, since the squared distance is $\gg n$ below $n/2$ and $\gg k$ above $2n$. The full sum is $1/\Pr(N=n)$.

Every partition with $N+D=n$ has weighted mass proportional to $e^{-tn}$. Thus (3) gives

$$
\frac{b(n)}{p(n)}
=\frac{\mathbb E[W\mathbf1_{\{N+D=n\}}]}{\Pr(N=n)}
\sim A=e^{3(1-\gamma)/2}\sqrt t.
$$

Section 1 gives the same asymptotic for $a(n)/p(n)$. Substitution of $t=\pi/\sqrt{6n}$ and $p(n)\sim e^{\pi\sqrt{2n/3}}/(4n\sqrt3)$ proves the theorem.

## Verification and sources

Run `python3 -I -B verify.py` with standard Python 3. It compares direct enumeration through $n=17$ with the transformation of Section 1 and checks the transformed counts against the published values through $n=40$. The finite calculations test the combinatorial interpretation. The asymptotic rests on the proof above.

The source was [A403226](https://oeis.org/A403226). Searches on 10 December 2026 by identifier and by the distinct-multiplicities condition, including a check of the Left to Solve GitHub pull requests, found no matching earlier proof. This is a bounded search and priority remains unverified. Classical inputs are the [Hardy–Ramanujan formula](https://dlmf.nist.gov/27.14.E8) and [Euler's integral](https://dlmf.nist.gov/5.2.E1) with the [digamma value at one](https://dlmf.nist.gov/5.4.E14). The argument concerns unrestricted integer partitions.
