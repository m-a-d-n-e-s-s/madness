
#include<madness/chem/gth_pseudopotential.h>
#include<stdexcept>
#include<cstdlib>
#include<fstream>


namespace madness {

    std::string resolve_gth_filename(const std::string& filename) {
        {
            std::ifstream f(filename.c_str());
            if (f.good()) return filename;
        }
        if (const char* env_dir = std::getenv("MRA_CHEMDATA_DIR")) {
            std::string cand = std::string(env_dir) + "/" + filename;
            std::ifstream f(cand.c_str());
            if (f.good()) return cand;
        }
#ifdef MRA_CHEMDATA_DIR
        {
            std::string cand = std::string(MRA_CHEMDATA_DIR) + "/" + filename;
            std::ifstream f(cand.c_str());
            if (f.good()) return cand;
        }
#endif
        return filename;
    }

    std::string gth_file_functional(const std::string& resolved_filename) {
        TiXmlDocument doc(resolved_filename);
        if (!doc.LoadFile()) return "";
        for (TiXmlElement* node = doc.FirstChildElement(); node; node = node->NextSiblingElement()) {
            if (strcmp(node->Value(), "name") != 0) continue;
            const char* functional = node->Attribute("functional");
            return functional ? functional : "";
        }
        return "";
    }

    double get_charge_from_file(const std::string filename, unsigned int atype) {
        bool debug = false;
        std::string resolved = resolve_gth_filename(filename);
        TiXmlDocument doc(resolved);
        if (!doc.LoadFile()) {
            // a std::runtime_error owns its message; MadnessException would keep a
            // pointer into a temporary string
            throw std::runtime_error("Failed to load GTH pseudopotential file: " + resolved);
        }

        bool success = false;
        for (TiXmlElement* node=doc.FirstChildElement(); node && !success; node=node->NextSiblingElement()) {
            if (strcmp(node->Value(),"name") == 0) {
                std::string name = node->GetText();
                if (debug) std::cout << "Loading pseudopotential file " << name << std::endl;
            }
            else if (strcmp(node->Value(), "atom") == 0) {
                const char* symbol = node->Attribute("symbol");
                if (symbol && std::string(symbol).find('-') != std::string::npos) continue;
                unsigned int atn = symbol_to_atomic_number(symbol);
                if (atype == atn) {
                    success = true;
                    if (debug) std::cout << "  found atomic pseudopotential " << symbol << std::endl;
                    int lmax = -1;
                    node->Attribute("lmax", &lmax);
                    // local part
                    TiXmlElement* xmlVLocal = node->FirstChildElement();
                    double zeff = 0.0; xmlVLocal->Attribute("Zeff", &zeff);
                    return zeff;
                }
            }
        }
        if (!success){
            MADNESS_EXCEPTION("Failed to find element in GTH pseudopotential file", 0);
        }
        
        return 0.;
    }

    const double ProjRLMFunctor::gamma_data[17] = {1.0, 0.0, 1.0/2.0, 0.0, 3.0/4.0, 0.0, 15.0/8.0, 0.0, 105.0/16.0, 0.0, 
        945.0/32.0, 0.0, 10395.0/64.0, 0.0, 135135.0/128.0, 0.0, 2027025.0/256.0};


}
