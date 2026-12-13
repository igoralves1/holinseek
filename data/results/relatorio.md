# HolinSeek — relatório de triagem

Gerado em 2026-11-01T18:18:00+00:00 (UTC)

## Como este resultado foi produzido

- **entrada**: /Users/ila/Documents/holinseek/data/exemplo/fago_sintetico.fasta
- **genomas**: 1
- **ORFs preditas**: 8
- **método de predição de genes**: orf-interno
- **método de topologia**: hidropatia de Kyte-Doolittle
- **nota mínima**: 0.4
- **janela de sintenia**: 6000 pb
- **critérios**: 50–150 aa · 1–4 TMD · GRAVY > 0.4 · cauda ≥ +3
- **camada de prosa**: camada de prosa desligada — somente o relatório determinístico

## Resumo

- candidatos acima do corte: **2**
- prioridade alta: 1 · média: 1 · baixa: 0

> Tudo abaixo é **predição computacional**. Nenhum candidato é uma holina até que a bancada mostre que é.

## Tabela

| # | proteína | genoma | nota | faixa | aa | TMD | GRAVY | cauda | endolisina |
|---|---|---|---|---|---|---|---|---|---|
| 1 | `fago_sintetico_demo_orf0002` | fago_sintetico_demo | 1.00 | alta | 63 | 3 | +0.93 | +3 | sim |
| 2 | `fago_sintetico_demo_orf0003` | fago_sintetico_demo | 0.84 | média | 124 | 1 | +0.65 | +1 | sim |

*camada de prosa desligada — somente o relatório determinístico*

## Candidato a candidato

## fago_sintetico_demo_orf0002

Candidato forte. Proteína de 63 aminoácidos com 3 hélice(s) transmembrana predita(s), hidrofobicidade global de +0.93 e cauda C-terminal de carga +3, situada no mesmo módulo genômico de uma provável hidrolase de parede celular. O conjunto reproduz a assinatura canônica de holina.

**Evidências**
- **comprimento** — atende: observado 63, esperado 50–150 aminoácidos. Holinas estão entre as menores proteínas funcionais de um genoma viral. Um polipeptídeo muito maior raramente tem a arquitetura compacta de poro que o mecanismo exige.
- **domínios transmembrana** — atende: observado 3, esperado 1–4 hélices. O número de hélices separa as classes I, II e III de holina. Nenhuma hélice significa que a proteína não se insere na membrana; muitas indicam um transportador, não uma holina.
- **hidrofobicidade** — atende: observado 0.9317, esperado GRAVY > 0.4. A proteína precisa particionar no interior apolar da bicamada. GRAVY é a média de Kyte-Doolittle sobre toda a cadeia e mede exatamente essa afinidade.
- **carga da cauda** — atende: observado 3, esperado q ≥ +3. Regra do interior positivo: a cauda que fica no citoplasma concentra Lys e Arg. É um dos critérios mais discriminantes entre holinas e outras proteínas pequenas de membrana.
- **início canônico** — atende: observado M, esperado metionina inicial. Checagem de sanidade da predição de genes. A ausência costuma indicar uma ORF truncada, não uma proteína real.
- **endolisina vizinha** — atende: observado fago_sintetico_demo_orf0003 a 288 pb, esperado hidrolase de parede celular no mesmo módulo. O critério de maior peso. Holina e endolisina formam um módulo funcional e viajam juntas no genoma: uma sem a outra raramente faz sentido biológico.
- **fase sobreposta** — atende: observado sim, esperado ORF embutida em fase deslocada (indício de antiholina). Muitos cassetes codificam a antiholina numa fase deslocada dentro do mesmo trecho. Quando aparece, reforça bastante a hipótese; quando falta, não a enfraquece.
- **indício da endolisina** — fago_sintetico_demo_orf0003 foi classificada como hidrolase por arranjo catalítico tipo muramidase.

**Ressalvas**
- As hélices transmembrana vêm de hidropatia de Kyte-Doolittle. Confirme com um preditor dedicado (DeepTMHMM, Phobius, TMbed) antes de qualquer conclusão.
- A predição não distingue holina de antiholina, nem determina a classe topológica — isso exige o mapeamento experimental da topologia.

**Próximo passo experimental**
- Rodar DeepTMHMM ou Phobius para confirmar a topologia predita.
- Predizer a estrutura (ColabFold) e buscar parentes estruturais com Foldseek — holinas divergem em sequência, mas menos em forma.
- Anotar o módulo inteiro em volta do candidato e verificar se o arranjo holina–endolisina–spanina está completo.
- Sintetizar o gene e acompanhar o efeito sobre o cultivo por densidade óptica, sob promotor induzível, seguindo as normas de biossegurança da instituição.

## fago_sintetico_demo_orf0003

Candidato plausível. Os atributos físico-químicos são compatíveis (1 hélice(s), GRAVY +0.65, cauda +1), mas parte dos critérios não foi atendida. Vale manter na lista, abaixo dos candidatos fortes.

**Evidências**
- **comprimento** — atende: observado 124, esperado 50–150 aminoácidos. Holinas estão entre as menores proteínas funcionais de um genoma viral. Um polipeptídeo muito maior raramente tem a arquitetura compacta de poro que o mecanismo exige.
- **domínios transmembrana** — atende: observado 1, esperado 1–4 hélices. O número de hélices separa as classes I, II e III de holina. Nenhuma hélice significa que a proteína não se insere na membrana; muitas indicam um transportador, não uma holina.
- **hidrofobicidade** — atende: observado 0.65, esperado GRAVY > 0.4. A proteína precisa particionar no interior apolar da bicamada. GRAVY é a média de Kyte-Doolittle sobre toda a cadeia e mede exatamente essa afinidade.
- **carga da cauda** — não atende: observado 1, esperado q ≥ +3. Regra do interior positivo: a cauda que fica no citoplasma concentra Lys e Arg. É um dos critérios mais discriminantes entre holinas e outras proteínas pequenas de membrana.
- **início canônico** — atende: observado M, esperado metionina inicial. Checagem de sanidade da predição de genes. A ausência costuma indicar uma ORF truncada, não uma proteína real.
- **endolisina vizinha** — atende: observado fago_sintetico_demo_orf0004 a 136 pb, esperado hidrolase de parede celular no mesmo módulo. O critério de maior peso. Holina e endolisina formam um módulo funcional e viajam juntas no genoma: uma sem a outra raramente faz sentido biológico.
- **fase sobreposta** — atende: observado sim, esperado ORF embutida em fase deslocada (indício de antiholina). Muitos cassetes codificam a antiholina numa fase deslocada dentro do mesmo trecho. Quando aparece, reforça bastante a hipótese; quando falta, não a enfraquece.
- **indício da endolisina** — fago_sintetico_demo_orf0004 foi classificada como hidrolase por sítio de amidase/peptidase dependente de zinco.

**Ressalvas**
- As hélices transmembrana vêm de hidropatia de Kyte-Doolittle. Confirme com um preditor dedicado (DeepTMHMM, Phobius, TMbed) antes de qualquer conclusão.
- A predição não distingue holina de antiholina, nem determina a classe topológica — isso exige o mapeamento experimental da topologia.

**Próximo passo experimental**
- Rodar DeepTMHMM ou Phobius para confirmar a topologia predita.
- Predizer a estrutura (ColabFold) e buscar parentes estruturais com Foldseek — holinas divergem em sequência, mas menos em forma.
- Anotar o módulo inteiro em volta do candidato e verificar se o arranjo holina–endolisina–spanina está completo.
