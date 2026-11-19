# Referência acadêmica, equivalência e licença

**Referência:** Bavaresco et al., *Simulating the quantum switch with quantum circuits is computationally hard* (Nature Communications 2025) — https://www.nature.com/articles/s41467-025-64996-6.

**Código:** https://github.com/mtcq/switch_simulation; pasta `SDP`, módulo `linkFAST.m`, sob GPL-3.0.

## O que foi verificado

A descrição pública do módulo MATLAB define, para um estado A e uma Choi B (entrada primeiro), o produto:

\[
A*B=\operatorname{Tr}_{\mathrm{in}}[(A^{\mathsf T}\otimes I)B].
\]

A implementação `apply_choi` usa essa identidade matemática. A composição serial de canais é testada contra dois métodos independentes escritos aqui: contração direta de índices e transposição parcial sobre a porta compartilhada.

## O que **não** foi verificado

Uma execução externa do `linkFAST.m` original foi reportada no MATLAB Online, com QETLAB, e passou em 24/24 casos complexos de estado→canal (dimensões 2→2, 3→3 e 2→3; erro máximo de Frobenius 1.241e-16). O teste original e o log reportado estão registrados em `scripts/qcl_verify_linkfast.m` e `evidence/linkfast-matlab-online-user-run.json`. **A cópia executada veio do pacote Zenodo; sua correspondência textual com a revisão Git, após normalização das quebras de linha, foi confirmada posteriormente no MATLAB Online.** Não foram validadas as permutações multi-slot nem a formulação SDP FO/QC-CC.

## Verificação adicional do switch restrito (MATLAB Online)

Foi executado `scripts/qcl_verify_switch_restricted.m` com a função `linkFAST.m` acadêmica, QETLAB, alvo de entrada fixo `|0⟩` e controle de entrada `|+⟩`, comparando o controle de saída depois de descartar o alvo com uma simulação independente por Kraus. Resultado **8/8 PASS**, erro máximo de Frobenius `1.1274368112207335e-16`, com quatro casos de coerência complexa não real. Evidência: `evidence/switch-restricted-matlab-online-user-run.json`.

O operador executou ainda uma comparação textual entre o `linkFAST.m` Zenodo e o arquivo da revisão Git fixada, com resultado **`true` após normalização CRLF/LF**. Isto resolve a correspondência da implementação textual, mas não estabelece uma identidade SHA byte a byte. Contabilizando o teste estado→canal: **32/32 testes externos passaram**. Nenhuma formulação SDP FO/QC-CC foi resolvida.

## GPL-3.0 e propriedade intelectual

O código científico deste pacote foi escrito independentemente; **não copia nem redistribui** o código MATLAB sob GPL-3.0. Leitura de artigos, fórmulas e métodos é distinta de incorporar código licenciado. Antes de reutilizar fontes GPL, revisar compatibilidade da licença do futuro projeto. A licença de distribuição do novo projeto **ainda não foi decidida**.

O commit Git de referência está fixado em `35804bc5a3a7d522d4f02becd8a9cba081078261` (`SDP/linkFAST.m`, blob `ed0887674f01882b6c83f8532e13b9f53ac50ddf`), e a equivalência textual da cópia Zenodo (com normalização de quebras de linha) foi reportada como confirmada no MATLAB Online. A revisão de atribuição/licença e a validação de escopo geral seguem pendentes.

**QC-CC:** Wechs, Dourdent, Abbott, Branciard (2021), PRX Quantum 2, 030335, https://doi.org/10.1103/PRXQuantum.2.030335. Caracterização por históricos (Proposição 5) é a referência normativa, não implementada no pacote atual.
