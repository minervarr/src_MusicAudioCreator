// Every voice of every digital instrument in double, for the preview (docs/26, docs/25).
#include "instrumento_rapido.hh"
#include "instrumentos/organo/sin_precision/organo_rapido.hh"
#include "instrumentos/piano/sin_precision/piano_rapido.hh"
#include "instrumentos/viola/sin_precision/viola_rapida.hh"
#include "instrumentos/sinte/sin_precision/sinte_rapido.hh"

namespace nava::inst {
VocesRapidas voces_rapidas(const Document& doc) {
    VocesRapidas v;
    organo_voces_rapidas(doc, v);
    piano_voces_rapidas(doc, v);
    viola_voces_rapidas(doc, v);
    sinte_voces_rapidas(doc, v);
    return v;
}
}  // namespace nava::inst
