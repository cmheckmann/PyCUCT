"""For testing a codon/amino acid frequency compare tool."""
import pytest
import project as p


def test_aa_frequency():
    # Calculates amino acid frequencies correctly
    assert p.aa_frequency(
        {"organism": {
            "TTT": 50, 
            "TTC": 150, 
            "TTA": 80, 
            "TTG": 80.0, 
            "CTT": 160,
            "CTC": 240.0,
            "CTA": 240,
            "CTG": 0,
            "GGG": 0,
        }}, {
            "F": ["TTT", "TTC"],
            "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
            "G": ["GGG"],
        }) == {"organism": {
            "F": 200,
            "L": 800,
            "G": 0,
        }}
    # Wrong units if input units are wrong
    assert p.aa_frequency(
        {"organism": {
            "TTT": 5, 
            "TTC": 15, 
            "TTA": 8, 
            "TTG": 8.0, 
            "CTT": 16,
            "CTC": 24.0,
            "CTA": 24,
            "CTG": 0,
            "GGG": 0,
        }}, {
            "F": ["TTT", "TTC"],
            "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
            "G": ["GGG"],
        }) != {"organism": {
            "F": 200,
            "L": 800,
            "G": 0,
        }}

def test_calc_excess():
    # Handles amino acid frequency case correctly
    assert p.calc_excess(
        {"organism1": {
            "F": 200,
            "L": 800,
            "G": 0,
            "A": 100,
            "C": 0,
            "E": 50,
            },
         "organism2": {
            "F": 300,
            "L": 300,
            "G": 0,
            "A": 100,
            "C": 0,
            "E": 50,
        }},
        {"organismA": {
            "F": 800,
            "L": 200,
            "G": 0,
            "A": 0,
            "C": 100,
            "E": 50,
            },
         "organismB": {
            "F": 300,
            "L": 300,
            "G": 0,
            "A": 0,
            "C": 100,
            "E": 50,
            }
        }
        ) == {
            "organism1": {
                "organismA": {
                    "F": pytest.approx(-60, abs=1e-6),
                    "L": pytest.approx(60, abs=1e-6),
                    "G": pytest.approx(0, abs=1e-6),
                    "A": pytest.approx(100.0, abs=1e-6),
                    "C": pytest.approx(-100.0, abs=1e-6),
                    "E": pytest.approx(0.0, abs=1e-6),
                },
                "organismB": {
                    "F": pytest.approx(-20, abs=1e-6),
                    "L": pytest.approx(45.454545, abs=1e-6),
                    "G": pytest.approx(0, abs=1e-6),
                    "A": pytest.approx(100.0, abs=1e-6),
                    "C": pytest.approx(-100.0, abs=1e-6),
                    "E": pytest.approx(0.0, abs=1e-6),
                }
            },
            "organism2": {
                "organismA": {
                    "F": pytest.approx(-45.454545, abs=1e-6),
                    "L": pytest.approx(20, abs=1e-6),
                    "G": pytest.approx(0, abs=1e-6),
                    "A": pytest.approx(100.0, abs=1e-6),
                    "C": pytest.approx(-100.0, abs=1e-6),
                    "E": pytest.approx(0.0, abs=1e-6),
                },
                "organismB": {
                    "F": pytest.approx(0.0, abs=1e-6),
                    "L": pytest.approx(0.0, abs=1e-6),
                    "G": pytest.approx(0.0, abs=1e-6),
                    "A": pytest.approx(100.0, abs=1e-6),
                    "C": pytest.approx(-100.0, abs=1e-6),
                    "E": pytest.approx(0.0, abs=1e-6),
                }
            }
        }
    
    # Handles codon frequency case correctly
    assert p.calc_excess(
        {"organism1": {
            "F": {"AAA": 200, "CCC": 800},
            "L": {"AAA": 800},
            "G": {"AAA": 0},
            "A": {"AAA": 100},
            "C": {"AAA": 0},
            "E": {"AAA": 50},
            },
         "organism2": {
            "F": {"AAA": 300, "CCC": 300},
            "L": {"AAA": 300},
            "G": {"AAA": 0},
            "A": {"AAA": 100},
            "C": {"AAA": 0},
            "E": {"AAA": 50},
        }},
        {"organismA": {
            "F": {"AAA": 800, "CCC": 800},
            "L": {"AAA": 200},
            "G": {"AAA": 0},
            "A": {"AAA": 0},
            "C": {"AAA": 100},
            "E": {"AAA": 50},
            },
         "organismB": {
            "F": {"AAA": 300, "CCC": 300},
            "L": {"AAA": 300},
            "G": {"AAA": 0},
            "A": {"AAA": 0},
            "C": {"AAA": 100},
            "E": {"AAA": 50},
            }
        }
        ) == {
            "organism1": {
                "organismA": {
                    "F": {"AAA": pytest.approx(-60, abs=1e-6), "CCC": pytest.approx(0, abs=1e-6)},
                    "L": {"AAA": pytest.approx(60, abs=1e-6)},
                    "G": {"AAA": pytest.approx(0, abs=1e-6)},
                    "A": {"AAA": pytest.approx(100.0, abs=1e-6)},
                    "C": {"AAA": pytest.approx(-100.0, abs=1e-6)},
                    "E": {"AAA": pytest.approx(0.0, abs=1e-6)},
                },
                "organismB": {
                    "F": {"AAA": pytest.approx(-20, abs=1e-6), "CCC": pytest.approx(45.454545, abs=1e-6)},
                    "L": {"AAA": pytest.approx(45.454545, abs=1e-6)},
                    "G": {"AAA": pytest.approx(0, abs=1e-6)},
                    "A": {"AAA": pytest.approx(100.0, abs=1e-6)},
                    "C": {"AAA": pytest.approx(-100.0, abs=1e-6)},
                    "E": {"AAA": pytest.approx(0.0, abs=1e-6)},
                }
            },
            "organism2": {
                "organismA": {
                    "F": {"AAA": pytest.approx(-45.454545, abs=1e-6), "CCC": pytest.approx(-45.454545, abs=1e-6)},
                    "L": {"AAA": pytest.approx(20, abs=1e-6)},
                    "G": {"AAA": pytest.approx(0, abs=1e-6)},
                    "A": {"AAA": pytest.approx(100.0, abs=1e-6)},
                    "C": {"AAA": pytest.approx(-100.0, abs=1e-6)},
                    "E": {"AAA": pytest.approx(0.0, abs=1e-6)},
                },
                "organismB": {
                    "F": {"AAA": pytest.approx(0.0, abs=1e-6), "CCC": pytest.approx(0.0, abs=1e-6)},
                    "L": {"AAA": pytest.approx(0.0, abs=1e-6)},
                    "G": {"AAA": pytest.approx(0.0, abs=1e-6)},
                    "A": {"AAA": pytest.approx(100.0, abs=1e-6)},
                    "C": {"AAA": pytest.approx(-100.0, abs=1e-6)},
                    "E": {"AAA": pytest.approx(0.0, abs=1e-6)},
                }
            }
        }

# Handles mixed case correctly
    with pytest.raises(TypeError):
        assert p.calc_excess(
            {"organism1": {
                "F": 200,
                "L": 800,
                "G": 0,
                "A": 100,
                "C": 0,
                "E": 50,
                },
            "organism2": {
                "F": 300,
                "L": 300,
                "G": 0,
                "A": 100,
                "C": 0,
                "E": 50,
            }},
        {"organismA": {
            "F": {"AAA": 800, "CCC": 800},
            "L": {"AAA": 200},
            "G": {"AAA": 0},
            "A": {"AAA": 0},
            "C": {"AAA": 100},
            "E": {"AAA": 50},
            },
         "organismB": {
            "F": {"AAA": 300, "CCC": 300},
            "L": {"AAA": 300},
            "G": {"AAA": 0},
            "A": {"AAA": 0},
            "C": {"AAA": 100},
            "E": {"AAA": 50},
            }
        }) 

# Handles missing codon in B correctly
    with pytest.raises(KeyError):
        assert p.calc_excess(
            {"organism1": {
            "F": {"AAA": 200, "CCC": 800},
            "L": {"AAA": 800},
            "G": {"AAA": 0},
            "A": {"AAA": 100},
            "C": {"AAA": 0},
            "E": {"AAA": 50},
            },
         "organism2": {
            "F": {"AAA": 300, "CCC": 300},
            "L": {"AAA": 300},
            "G": {"AAA": 0},
            "A": {"AAA": 100},
            "C": {"AAA": 0},
            "E": {"AAA": 50},
        }},
        {"organismA": {
            "F": {"AAA": 800},
            "L": {"AAA": 200},
            "G": {"AAA": 0},
            "A": {"AAA": 0},
            "C": {"AAA": 100},
            "E": {"AAA": 50},
            },
         "organismB": {
            "F": {"AAA": 300, "CCC": 300},
            "L": {"AAA": 300},
            "G": {"AAA": 0},
            "A": {"AAA": 0},
            "C": {"AAA": 100},
            "E": {"AAA": 50},
            }
        }) 

def test_load_codon_frequency():
    # Loads DNA and RNA correctly
    assert p.load_codon_frequency("./testfiles/test_codon1.txt") == {
        "organism": {
            "TTT": 15.6, "TCT": 15.6, "TAT": 15.6, "TGT": 15.6,
            "TTC": 15.6, "TCC": 15.6, "TAC": 15.6, "TGC": 15.6,
            "TTA": 15.6, "TCA": 15.6, "TAA": 15.6, "TGA": 15.6,
            "TTG": 15.7, "TCG": 15.7, "TAG": 15.7, "TGG": 15.7,
            "CTT": 15.6, "CCT": 15.6, "CAT": 15.6, "CGT": 15.6,
            "CTC": 15.6, "CCC": 15.6, "CAC": 15.6, "CGC": 15.6,
            "CTA": 15.6, "CCA": 15.6, "CAA": 15.6, "CGA": 15.6,
            "CTG": 15.7, "CCG": 15.7, "CAG": 15.7, "CGG": 15.7,
            "ATT": 15.6, "ACT": 15.6, "AAT": 15.6, "AGT": 15.6,
            "ATC": 15.6, "ACC": 15.6, "AAC": 15.6, "AGC": 15.6,
            "ATA": 15.6, "ACA": 15.6, "AAA": 15.6, "AGA": 15.6,
            "ATG": 15.7, "ACG": 15.7, "AAG": 15.7, "AGG": 15.7,
            "GTT": 15.6, "GCT": 15.6, "GAT": 15.6, "GGT": 15.6,
            "GTC": 15.6, "GCC": 15.6, "GAC": 15.6, "GGC": 15.6,
            "GTA": 15.6, "GCA": 15.6, "GAA": 15.6, "GGA": 15.6,
            "GTG": 15.7, "GCG": 15.7, "GAG": 15.7, "GGG": 15.7,
        }
    }

    # Too few codons
    with pytest.raises(SystemExit):
        p.load_codon_frequency("./testfiles/test_codon2.txt")

    # Frequencies don't add up to 1000
    with pytest.raises(SystemExit):
        p.load_codon_frequency("./testfiles/test_codon3.txt")

    # Duplicate codon
    with pytest.raises(SystemExit):
        p.load_codon_frequency("./testfiles/test_codon4.txt")
    
    # Invalid codon
    with pytest.raises(SystemExit):
        p.load_codon_frequency("./testfiles/test_codon5.txt")
    
    # Gibberish file
    with pytest.raises(SystemExit):
        p.load_codon_frequency("./testfiles/test_gibberish.txt")
    
    # DNA translation table
    with pytest.raises(SystemExit):
        p.load_codon_frequency("./testfiles/test_dna1.txt")
    
    # no file
    with pytest.raises(SystemExit):
        p.load_codon_frequency("")


def test_load_dna_translation():
    assert p.load_dna_translation("./testfiles/test_dna1.txt") == {
        "TTT": "F", "TCT": "S", "TAT": "Y", "TGT": "C", 
        "TTC": "F", "TCC": "S", "TAC": "Y", "TGC": "C", 
        "TTA": "L", "TCA": "S", "TAA": "*", "TGA": "*", 
        "TTG": "L", "TCG": "S", "TAG": "*", "TGG": "W", 
        "CTT": "L", "CCT": "P", "CAT": "H", "CGT": "R", 
        "CTC": "L", "CCC": "P", "CAC": "H", "CGC": "R", 
        "CTA": "L", "CCA": "P", "CAA": "Q", "CGA": "R", 
        "CTG": "L", "CCG": "P", "CAG": "Q", "CGG": "R", 
        "ATT": "I", "ACT": "T", "AAT": "N", "AGT": "S", 
        "ATC": "I", "ACC": "T", "AAC": "N", "AGC": "S", 
        "ATA": "I", "ACA": "T", "AAA": "K", "AGA": "R", 
        "ATG": "M", "ACG": "T", "AAG": "K", "AGG": "R", 
        "GTT": "V", "GCT": "A", "GAT": "D", "GGT": "G", 
        "GTC": "V", "GCC": "A", "GAC": "D", "GGC": "G", 
        "GTA": "V", "GCA": "A", "GAA": "E", "GGA": "G", 
        "GTG": "V", "GCG": "A", "GAG": "E", "GGG": "G", 
    }

    # Codon missing
    with pytest.raises(SystemExit):
        p.load_dna_translation("./testfiles/test_dna2.txt")

    # Duplicate codon
    with pytest.raises(SystemExit):
        p.load_dna_translation("./testfiles/test_dna3.txt")

    # Invalid codon
    with pytest.raises(SystemExit):
        p.load_dna_translation("./testfiles/test_dna4.txt")
    
    # codon usage table
    with pytest.raises(SystemExit):
        p.load_dna_translation("./testfiles/test_codon1.txt")

    # no file
    with pytest.raises(SystemExit):
        p.load_dna_translation("")


def test_relative_codon_frequency():
    # Calculates relative codon usage correctly and ignores organisms without codon frequency
    assert p.relative_codon_frequency(
        {"organism": {
            "TTT": 5, 
            "TTC": 15, 
            "TTA": 8, 
            "TTG": 8.0, 
            "CTT": 16,
            "CTC": 24.0,
            "CTA": 24,
            "CTG": 0,
            "GGG": 0,
            },
         "organism2": {
            "TTT": 50, 
            "TTC": 30, 
            "TTA": 5, 
            "TTG": 5, 
            "CTT": 5,
            "CTC": 5,
            "CTA": 0,
            "CTG": 0,
            "GGG": 0,
            }
        }, {
            "F": ["TTT", "TTC"],
            "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
            "G": ["GGG"],
        }, {
            "organism": {
                "F": 20,
                "L": 80,
                "G": 0,
        },  "organism2": {
                "F": 80,
                "L": 20,
                "G": 0,
        },  "nonsense": {
                "F": 20,
                "L": 80,
                "G": 0,
        }}
    ) == {"organism": {
            "F": {"TTT": 250, "TTC": 750,},
            "L": {"TTA": 100, "TTG": 100, "CTT": 200, "CTC": 300, "CTA": 300, "CTG": 0},
            "G": {"GGG": 0},
        }, "organism2": {
            "F": {"TTT": 625, "TTC": 375,},
            "L": {"TTA": 250, "TTG": 250, "CTT": 250, "CTC": 250, "CTA": 0, "CTG": 0},
            "G": {"GGG": 0},
        }
        }
    
    # Codon and amino acid frequency need to be self-consistent
    assert p.relative_codon_frequency(
        {"organism": {
            "TTT": 250, 
            "TTC": 750, 
            "TTA": 100, 
            "TTG": 100, 
            "CTT": 200,
            "CTC": 300,
            "CTA": 300,
            "CTG": 0,
            "GGG": 0,
        }}, {
            "F": ["TTT", "TTC"],
            "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
            "G": ["GGG"],
        }, {
            "organism": {
                "F": 200,
                "L": 800,
                "G": 0,
        },  "nonsense": {
                "F": 200,
                "L": 800,
                "G": 0,
        }}
    ) != {"organism": {
            "F": {"TTT": 250, "TTC": 750,},
            "L": {"TTA": 100, "TTG": 100, "CTT": 200, "CTC": 300, "CTA": 300, "CTG": 0},
            "G": {"GGG": 0},
        }}
    

def test_reverse_translation():
    # Corretly reverse translates several cases
    assert p.reverse_translation({
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",  
        "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", 
        "GGG": "G"
    }) == {
        "F": ["TTT", "TTC"],
        "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
        "G": ["GGG"]
    }
    
    # Handles empty set as expected
    assert p.reverse_translation({}) == {}

    # Handles nonesense set of correct format as expected
    assert p.reverse_translation({1: 4, 2: 4, 3: "banana"}) == {4: [1, 2], "banana": [3]}

    # TypeError if not passed a dictionary
    with pytest.raises(TypeError):
         p.reverse_translation("banana")
    
        # TypeError if not passed a dictionary
    with pytest.raises(TypeError):
         p.reverse_translation(["banana"])

    # TypeError if passed a dictionary with non-hashable value
    with pytest.raises(TypeError):
         p.reverse_translation({"key": {}})