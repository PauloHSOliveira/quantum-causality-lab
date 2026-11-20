# Sprint 4.14 — objetivo linear SU(2)-invariante não constante e preflight FO4 isolado

**Escopo:** Quantum Causality Lab, QCL-MATH-001/v0.2.1, FO CT 1/2/4 slots qubit, v0.4.14a1 experimental. **Nenhum SDP FO4 foi resolvido. Nenhuma das 1.225 igualdades da base QCS-01 foi imposta. FO, MIX, QC-CC e QCS-01 permanecem UNKNOWN.**

## Objetivo exato — não é a normalização do comb

Sejam `P=F=C⊗T`, `d_P=d_F=4`; todos os slots recebem o canal identidade **somente no benchmark**. Definimos o canal unitário externo conhecido `U_Z=Z_C⊗I_T`, cuja Choi não normalizada é `J_Z=|U_Z⟩⟩⟨⟨U_Z|`, de dimensão 16×16. Para um comb FO determinístico físico `W`, a ligação produz uma Choi CPTP `J_out=L_Id(W)` e o objetivo linear é

\[
\max_{W\in \mathrm{FO\_\sigma}}\,\operatorname{Tr}[J_Z\,L_{\mathrm{Id}}(W)]\,.
\]

Como `J_Z` é posto um, `λmax(J_Z)=4` e `Tr(J_out)=4` para todo canal CPTP externo, temos `Tr(J_Z J_out) ≤ 16`. Esse limite é atingível com uma estratégia FO física em **qualquer ordem fixa**: roteia-se o alvo sequencialmente pelas caixas, preserva-se o controle na memória e aplica-se `Z` ao controle na saída. A testemunha está inteiramente no setor SU(2) `j=0` e foi construída alterando o sinal do vetor de Choi do controle de `|00⟩+|11⟩` para `|00⟩−|11⟩`.

Outras duas estratégias FO físicas servem de contraprovas à hipótese de objetivo constante:

| Estratégia física | Objetivo |
|---|---:|
| Controle identidade, alvo pelas caixas | 0 |
| Comb ignorando caixas, saída CT completamente despolarizada | 1 |
| Controle `Z`, alvo pelas caixas | 16 |

A interpolação convexa `0.25 W_Z + 0.75 W_Id` é um comb FO e produz valor `4`. O objetivo é linear e distingue múltiplas estratégias. O canal de controle `Z` com identidade no alvo comuta com a conjugação global por SU(2) no alvo; testes com 10 rotações de SU(2) verificam numericamente a invariância. A prova do limite 16 usa apenas positividade e traço de canais CPTP, **não é certificado dual extraído do Clarabel**.

O benchmark **não representa o quantum switch para dois canais desconhecidos**. Todas as inserções foram canais identidade, e a ordem `AABB`/`ABAB`/etc. não é observável nessa calibração. O objetivo analítico 16 não informa viabilidade FO do switch universal.

## Construções implementadas

- `src/qclab/qcs01_su2_fo4_objective.py`: Choi `J_Z`; testemunha FO que aplica `Z` ao controle; ligação e adjunto no comutante para 1,2,4 slots; testes de duas testemunhas FO e uniformemente despolarizante; validação causal/PSD e invariância SU(2).
- `src/qclab/qcs01_su2_fo4_nontrivial_sdp.py`: SDP CVXPY de **1 e 2 slots** para o objetivo `J_Z`, com todos os blocos PSD de Schur e todas as restrições causais reduzidas; serialização de testemunhas e verificação independente. Valor analítico de referência: 16. Status `optimal_inaccurate` é registrado literalmente, sem conversão para prova rigorosa.
- `scripts/run_qcs01_su2_fo4_objective.py` e `verify_...objective.py`: auditoria solver-free para 1,2,4 slots; hashes SHA-256 de código, replay numérico e rejeição de adulteração.
- `scripts/run_qcs01_su2_fo4_nontrivial_sdp.py` e `verify_...nontrivial_sdp.py`: calibração conic CVXPY/Clarabel em 1 ou 2 slots, e somente inventário para quatro slots. No modelo de quatro slots, `--dry-run` não canonicaliza.
- `scripts/probe_qcs01_su2_fo4_canonicalization.py`: experimental, **opcional**, opt-in explícito para canonicalização CVXPY FO4 em processo filho isolado; watchdog via `psutil`, RAM RSS amostrada e tempo máximo. **Nunca chama `model.solve()` para FO4.** A coleta `ru_maxrss` e a amostragem de RSS não são limites rígidos em nível de kernel/cgroup; um pico entre amostras ou OOM precoce pode escapar ao watchdog. Use apenas com capacidade livre e sob supervisão.

O mapa causal de quatro slots é montado a partir das operações esparsas já verificadas na Sprint 4.13; a função CVXPY FO4 **não substitui** o bloqueio em `cvx_causal_map` da Sprint anterior. Existe apenas no fluxo isolado opt-in desta Sprint.

## Resultados locais verificáveis

- **30 testes aprovados, 1 teste conic omitido** no ambiente isolado porque `cvxpy` não está instalado nele.
- Para n=1,2,4: objetivo da testemunha `Z` `16.000000000000014`, `16.000000000000014`, `16.000000000000018`; testemunha de controle identidade `0`; caso despolarizante `1`.
- No caso de quatro slots: resíduo causal da testemunha física `9.42055475210265e-16`; erro da Choi de referência `4.440892098500626e-15`.
- FO4: apenas preflight `FO4_CAPACITY_ONLY_CANONICALIZATION_NOT_ATTEMPTED`; seis blocos PSD `168,360,300,140,36,4`; `268.736` variáveis Hermitianas reais, `21.356` entradas causais reduzidas; estimativa CSR elementar da Sprint 4.13 **não** é RAM do CVXPY.
- **Nenhuma chamada ao solver CVXPY/Clarabel** neste ambiente; o confronto real de 2 slots e a canonicalização FO4 estão pendentes no Mac.

## Reproduzir no Mac (patch da Sprint 4.13 já aplicado)

```bash
cd ~/Documents/Lab/quantum-causality-lab

OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest \
  tests/test_qcs01_su2_fo4_objective.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_fo4_objective.py \
  --output evidence/qcs01-su2-fo4-nontrivial-objective-local.json
.venv312/bin/python scripts/verify_qcs01_su2_fo4_objective.py \
  evidence/qcs01-su2-fo4-nontrivial-objective-local.json

# Inventário FO4; NÃO canonicaliza e NÃO chama solver:
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_fo4_nontrivial_sdp.py \
  --n-slots 4 --dry-run \
  --output evidence/qcs01-su2-fo4-nontrivial-capacity-local.json
.venv312/bin/python scripts/verify_qcs01_su2_fo4_nontrivial_sdp.py \
  evidence/qcs01-su2-fo4-nontrivial-capacity-local.json

# Solver real APENAS com DOIS slots:
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_su2_fo4_nontrivial_sdp.py \
  --n-slots 2 --solver CLARABEL \
  --output evidence/qcs01-su2-fo2-nontrivial-clarabel-local.json
.venv312/bin/python scripts/verify_qcs01_su2_fo4_nontrivial_sdp.py \
  evidence/qcs01-su2-fo2-nontrivial-clarabel-local.json
```

**Preflight do monitor FO4, totalmente seguro e sem filho/canonicalização:**

```bash
.venv312/bin/python scripts/probe_qcs01_su2_fo4_canonicalization.py \
  --output evidence/qcs01-su2-fo4-canonicalization-preflight-local.json
```

**Experimento FO4 opcional com risco de consumo alto de memória** (não executado nesta Sprint; exige `psutil` instalado na venv):

```bash
OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/probe_qcs01_su2_fo4_canonicalization.py \
  --allow-fo4-canonicalization --rss-limit-mib 4096 --wall-limit-seconds 180 \
  --output evidence/qcs01-su2-fo4-canonicalization-guarded-local.json
```

O watchdog amostra RSS aproximadamente a cada 50 ms e encerra o grupo de processos se observar excesso; **não garante proteção absoluta contra esgotamento de RAM**. O relatório distingue `CANONICALIZED_FO4_NO_SOLVE`, `MEMORY_WATCHDOG_TERMINATED`, `WALL_WATCHDOG_TERMINATED` e falha do worker. **Nenhum status implica solução do SDP FO4**. Não confundir sucesso de canonicalização com viabilidade do sistema causal completo.

## Portão para a Sprint 4.15

Só após revisão de um relatório de canonicalização FO4 *real* com `solver_data_A_shape`, `nnz`, RSS e evidências de integridade, avaliar um solve controlado de um objetivo invariante conhecido. Em seguida, integrar as 1.225 igualdades do switch universal, com base algébrica e covariância comprovadas. FO, MIX, QC-CC e QCS-01 seguem `UNKNOWN`.
