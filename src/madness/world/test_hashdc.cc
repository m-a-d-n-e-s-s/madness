/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <madness/world/MADworld.h>
#include <madness/world/worlddc.h>

using namespace madness;
using namespace std;

// User defined key class that we don't want to modify
struct Key {
    int k;
    Key() : k(-1) {}
    Key(int k) : k(k) {}

    bool operator==(const Key& b) const {
        return k==b.k;
    }
};

ostream& operator<<(ostream&s, const Key& key) {
    s << "Key(" << key.k << ")";
    return s;
}

// Make the key serialiable using non-intrusive mechanism
namespace madness {
    namespace archive {
        template <class Archive>
        struct ArchiveSerializeImpl<Archive,Key> {
            static inline void serialize(const Archive& ar, Key& obj) {
                ar & obj.k;
            }
        };
    }
}

// Make the key hashable using non-intrusive mechanism
hashT hash_value(const Key& key) {
    return key.k;
}

int main(int argc, char** argv) {
    initialize(argc,argv);
    World world(SafeMPI::COMM_WORLD);

    WorldContainer<Key,double> fred(world);

    fred.replace(Key(99),99.0);

    cout << fred.find(Key(99)).get()->second << endl;

    WorldContainer<Key,double>::iterator it = fred.find(Key(99));
    // WorldContainer<Key,double>::pairT& p = *it;
    // cout << p;
    using madness::operators::operator<<;
    cout << *it;

    WorldContainer<Key,double>::const_iterator c_it = it;
    const WorldContainer<Key,double>::pairT& cp = *c_it;
    cout << cp;

    // This fails because as shown above cannot derefence const iterator
    // ... works OK for non-const
    cout << *it << endl;
    cout << *c_it << endl;

    world.gop.fence();
    finalize();
    return 0;
}
