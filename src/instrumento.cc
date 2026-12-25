// Every voice of every digital instrument (docs/26): the list the faithful references walk through.
#include "instrumento.hh"
#include "instrumentos/organo/preciso/organo_preciso.hh"
#include "instrumentos/piano/preciso/piano_preciso.hh"
#include "instrumentos/viola/preciso/viola_preciso.hh"
#include "instrumentos/sinte/preciso/sinte_preciso.hh"

namespace nava::inst {

VocesPrecisas voces_precisas(const Document& doc) {
    VocesPrecisas v;
    organo_voces_precisas(doc, v);
    piano_voces_precisas(doc, v);
    viola_voces_precisas(doc, v);
    sinte_voces_precisas(doc, v);
    return v;
}

}  // namespace nava::inst
