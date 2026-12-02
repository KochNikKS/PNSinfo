# coding: utf-8

# TODO выставить правильно концентрацию полинуклеотида по умолчанию (для коммандной строки для веб-интерфейса)


import math
import re
from os import get_terminal_size
from common_utils import mwprod, mwsum, sub_strings, DotDict, is_number, tryfunc
from common_utils import strfilter, REGroups, dzip, merge_symbols, conv_resub, mcount

META = "<b>N.B. <U>Duplex-related values are presented in parentheses.</U></b> \n\n" \
       "<b>Description:</b>\n" \
       "Types: the types of nucleic acids in direct and complementary sequences;\n" \
       "Length: the length of the cleaned sequence;\n" \
       "MW: the molecular weight (mass) of a given polynucleotide (MW of DNA polynucleotides calculated );\n" \
       "MolеculeMass (g): the mass of one molecule of a given polynucleotide;\n" \
       "GC(%): GC content (%) of a given polynucleotide (G content/C content);\n" \
       "Seq: direct sequence of polynucleotide analyzed;\n" \
       "cSeq, rSec, rcSeq: complementary, reverse and reverse-complementary sequences;" \
       "(all sequences could be followed by the corresponding aminoacid sequences read from the 0, 1st and 3rd " \
       "nt of 1st triplet)\n" \
       "Removed: letters, that were removed from the oligonucleotide as incorrect;\n" \
       "\n" \
       "<b>If presented:</b>\n" \
       "Amount: the number of molecules (moles) to calculate the corresponding mass;\n" \
       "N_molecules: the number of molecules in a given number of moles;\n" \
       "CalculatedMass (g): calculated mass of a given number of molecules;\n" \
       "GivenMass: the mass of a given polynucleotide to calculate the corresponding number of molecules;\n" \
       "CalculatedAmount: the number of molecules/moles in a given mass of a given polynucleotide;\n" \
       "Tm1, Tm2 (if presented): Tm of the polynucleotide analyzed calculated used two nearest neighbors " \
       "tables (for DNA) (SantaLucia J, 1998 and SantaLucia J, Hicks D, 2004);\n"

DNA, RNA = 'DNA', 'RNA'

baseMW = {DNA: {'A': 313.20674, 'G': 329.20592, 'C': 289.18196, 'T': 304.19322, "synth_corr": -61.96, 'monophosphate+': 79.0},
          RNA: {'A': 329.20592, 'G': 345.20554, 'C': 305.18136, 'U': 306.16608, "synth_corr": 159.00}}

Avogadro = 6.02214076e+23 
           

#  John SantaLucia, Jr.* 1998 doi: 10.1073/pnas.95.4.1460
nn_dd_classic = {'AATT': (-7.9, -22.2), 'ATTA': (-7.2, -20.4), 'TAAT': (-7.2, -21.3), 'CAGT': (-8.5, -22.7),
                 'GTCA': (-8.4, -22.4), 'CTGA': (-7.8, -21.0), 'GACT': (-8.2, -22.2), 'CGGC': (-10.6, -27.2),
                 'GCCG': (-9.8, -24.4), 'GGCC': (-8.0, -19.9), 'GCinitiation': (0.1, -2.8), 'ATinitiation': (2.3, 4.1),
                 'symm_corr': (0, -1.4)}

# John SantaLucia, Jr. and Donald Hicks 2004 doi: 10.1146/annurev.biophys.32.110601.141800
nn_dd_2004 = {'AATT': (-7.6, -21.3), 'ATTA': (-7.2, -20.4), 'TAAT': (-7.2, -20.4), 'CAGT': (-8.5, -22.7),
              'GTCA': (-8.4, -22.4), 'CTGA': (-7.8, -21.0), 'GACT': (-8.2, -22.2), 'CGGC': (-10.6, -27.2),
              'GCCG': (-9.8, -24.4), 'GGCC': (-8.0, -19.0), 'Initiation': (0.2, -5.7), 'ATinitiation': (2.2, 6.9),
              'symm_corr': (0, -1.4)}

# Chen JL, Dishler AL, Kennedy SD, Yildirim I, Liu B, Turner DH, Serra MJ., 2012 doi: 10.1021/bi3002709.
nn_rr = {'AAUU': (-7.09, -19.8), 'AUUA': (-9.11, -25.8), 'UAAU': (-8.50, -22.9), 'CAGU': (-11.03, -28.8),
         'GUCA': (-11.98, -31.3), 'CUGA': (-10.90, -28.5), 'GACU': (-13.21, -34.9), 'CGGC': (-10.88, -27.4),
         'GCCG': (-16.04, -40.6), 'GGCC': (-14.18, -35.0), 'GUUG': (-13.83, -46.9), 'GGUU': (-17.82, -56.7),
         'AGUU': (-3.96, -11.6), 'UGAU': (-0.96, -1.8), 'UUAG': (-10.38, -31.8), 'UGGU': (-12.64, -38.9),
         'AUUG': (-7.39, -21.0), 'CGGU': (-5.56, -13.9), 'CUGG': (-9.44, -24.7), 'GGCU': (-7.03, -16.8),
         'GUCG': (-11.09, -28.8), 'Initiation': (6.40, 6.99), 'AUinitiation': (3.85, 11.04), 'symm_corr': (0, -1.4)}

# Banerjee D, Tateishi-Karimata H, Ohyama T, Ghosh S, Endoh T, Takahashi Sh, Sugimoto N, 2020,
# doi: https://doi.org/10.1093/nar/gkaa572
nn_rd = {"AATT": (-7.8, -22.9), "ACTG": (-10.1, -27.3), "AGTC": (-9.4, -26.2), "AUTA": (-5.8, -17.5),
         "CAGT": (-9.8, -27.4), "CCGG": (-9.5, -24.8), "CGGC": (-9.0, -24.3), "CUGA": (-6.1, -17.9),
         "GACT": (-8.6, -22.7), "GCCG": (-10.6, -27.7), "GGCC": (-13.3, -35.7), "GUCA": (-9.3, -25.5),
         "UAAT": (-6.6, -19.7), "UCAG": (-6.5, -16.3), "UGAC": (-8.9, -23.3), "UUAA": (-7.4, -24.3),
         "GC+_init": (0, -4.9), "GC-_init": (0, -7.0)}

COMPLEMENTS = {'DNA_complement': {'A': 'T', 'T': 'A', 'U': 'A', 'C': 'G', 'G': 'C'},
               'RNA_complement': {'A': 'U', 'T': 'A', 'U': 'A', 'C': 'G', 'G': 'C'}}

aa_table = {'AUU': 'I', 'AUC': 'I', 'AUA': 'I', 'CUU': 'L', 'CUC': 'L', 'CUA': 'L', 'CUG': 'L', 'UUA': 'L', 'UUG': 'L',
            'GUU': 'V', 'GUC': 'V', 'GUA': 'V', 'GUG': 'V', 'UUU': 'F', 'UUC': 'F', 'AUG': 'M', 'UGU': 'C', 'UGC': 'C',
            'GCU': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A', 'GGU': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G', 'CCU': 'P',
            'CCC': 'P', 'CCA': 'P', 'CCG': 'P', 'ACU': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T', 'UCU': 'S', 'UCC': 'S',
            'UCA': 'S', 'UCG': 'S', 'AGU': 'S', 'AGC': 'S', 'UAU': 'Y', 'UAC': 'Y', 'UGG': 'W', 'CAA': 'Q', 'CAG': 'Q',
            'AAU': 'N', 'AAC': 'N', 'CAU': 'H', 'CAC': 'H', 'GAA': 'E', 'GAG': 'E', 'GAU': 'D', 'GAC': 'D', 'AAA': 'K',
            'AAG': 'K', 'CGU': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R', 'AGA': 'R', 'AGG': 'R', 'UAA': '*', 'UAG': '*',
            'UGA': '*'}

R = 1.987  # universal gas constant (1.987 cal/K⋅mol)


# ============================== service functions =====================================================================
# def _preproc_sb(block: str):
#     return merge_symbols(line=block.replace('\n', ';').replace('\t', ','), keys=(';', ',')).strip(';').split(';')


def _massconvert(mass: str | int | float):
    """
    Acceptable units: kg, g, mg, mkg, ug, ng, pg, fg
    :param mass: string  # mass of polynucleotide to convert into mkg (for example: '1ng') without space.
    :return: int  # corresponding mass in g

    >>> print(_massconvert('10kg'))
    10000.0
    >>> print(_massconvert("0.96pg"))
    9.6e-13
    >>> print(_massconvert(10))
    10
    """
    possible_units = ('kg', 'ng', 'mkg', 'ug', 'mg', 'pg', 'fg', 'g')
    g_factor = {'kg': 1e+3, 'ng': 1e-9, 'mkg': 1e-6, 'ug': 1e-6, 'mg': 1e-3, 'pg': 1e-12, 'fg': 1e-15, 'g': 1}
    if type(mass) is str and mass.endswith('g'):
        mass = mass.replace(' ', '')
        units = [prefix for prefix in possible_units if prefix in mass]
        if len(units) > 1:
            units.pop(units.index('g'))
            unit = max(units)
        elif len(units) == 1:
            unit = units[0]
        else:
            unit = 'g'

        factor = g_factor[unit]
        value = mass[:-len(unit)]
        if is_number(value):
            return float(value) * factor
        else:
            raise ValueError(f'Incorrect mass: {value} ({mass})')
    elif type(mass) in (int, float):
        return mass  # in grams
    else:
        raise ValueError(f'Incorrect mass: {mass} ({type(mass)})')


def _molesconvert(molnum: str | float = '0'):
    """
    Acceptable units: mol, mole, moles, kmol, kilomol, mmol, millimol, mkmol, umol, mikromol, nmol, nanomol, picomol,
    pmol, femtomol, fmol
    :param molnum: str  # the ammount of substance in moles or molecules
    :return: int|float  # the ammount of substance in molecules

    >>> a = _molesconvert('1.23E+34')
    >>> print(a)
    1.23e+34
    >>> print(_molesconvert('12mol'))
    7.226568912e+24
    >>> print(f'{_molesconvert("1 kilomole") :.8E}')
    6.02214076E+26
    >>> print(f'{_molesconvert("1fmol") :.4E}')
    6.0221E+08
    """
    # raise ValueError (molnum, type(molnum) is str and is_number(molnum))
    factors = {'k': 1e+3, 'kilo': 1e+3, 'm': 1e-3, 'mili': 1e-3, 'mk': 1e-6, 'mikro': 1e-6, 'u': 1e-6,
               'n': 1e-9, 'nano': 1e-9, 'p': 1e-12, 'pico': 1e-12, 'femto': 1e-15, 'f': 1e-15}
    molnum = tryfunc(lambda x: x.replace(' ', ''), molnum)

    if type(molnum) is str and any(molnum.endswith(unit) for unit in ['mol', 'moles', 'mole', 'M', 'Mole', 'Moles',
                                                                      'Mol']):
        units = sub_strings(['mol', 'moles', 'mole', 'M', 'Mole', 'Moles', 'Mol'], molnum, where=1)
        unit_index = units[1][0][1]
        mnum = molnum[:unit_index]
        prefixes = [prefix for prefix in factors if mnum.endswith(prefix)]
        prefix = max(prefixes) if len(prefixes) > 1 else 'mol' if len(prefixes) == 0 else prefixes[0]
        factor = factors.get(prefix, 1)
        number = mnum[:-len(prefix)] if prefix != 'mol' else mnum        
        try:            
            return float(number) * factor * Avogadro
        except ValueError:
            raise ValueError(f'Incorrect value found:{mnum}/{number} ({molnum})')
    elif (type(molnum) is str and is_number(molnum)) or type(molnum) in (int, float):
        return float(molnum)
    else:
        raise ValueError(f'>{molnum}< of type: {type(molnum)}')


def _trs_frmt(translation: list, newline='\n', spc=' ', translate='none') -> str:
    """
    Format translations
    """
    spc = spc if translate == 'match' else ''
    return newline.join(((spc * i) if translate == 'match' else f'[+{i}] '
                         ) + ''.join(f'{spc}{aa}{spc}' for aa in translation[i]) for i in range(0, 3)) + newline


def _name_val(name: str, record: DotDict, translate='none', spc=' ', nl='\n', precision=6, moles_units='Mol'):
    """
    Returns formatted values corresponding to the column names (name argument) enlisted in the header defined in the
    main() function).

    If type of value is list and len of value in relation_dict is higher than 2:
        first value -> key in record
        second etc. keys -> keys in record[first_key]
    """

    def _readable(value, fp=3):
        """
        preparing values for presentation in web-ui
        """
        
        readable_value = f'{value:.{fp}F}' if (type(value) is float and 1E-6 < value <= 1000000) else f'{value:.{fp}E}' if (type(value) is float) else value        
        # print(type(value), value, readable_value, f'precision: {fp}')
        return readable_value
    
    moles_factor = {'Mol': 1, 'mMol': 1E+3, 'uMol': 1E+6, 'nMol': 1E+9, 'pMol': 1E+12, 'fMol': 1E+15}.get(moles_units, 1)
    p = precision
    st, cst = record.seqtype, record.cseqtype

    relation_dict = {'Name': 'seqname',
                     'Types': ['seqtype', 'cseqtype'],
                     'Length': 'length',
                     'RawLength': 'raw_length',
                     'MW': ['mw', 'dmw'],
                     'GC (%)': ['gc_cont', 'gc', 'g', 'c'],
                     'MoleculeMass (g)': ['molw', 'dmolw'],
                     'Tm': ['tm1', 'tm2'] if st == DNA and cst == DNA else 'tm1',
                     'Amount': 'molnum',
                     'N_molecules': 'molecules',
                     'CalculatedMass (g)': ['xmolw', 'dxmolw'],
                     'GivenMass': 'mass',
                     'CalculatedAmount': ['molinxg', 'molesinxg', 'dmolinxg', 'dmolesinxg'],                     
                     'Seq': 'dseqtrs' if translate in ('plain', 'match') else 'seq',
                     'cSeq': 'cseqtrs' if translate in ('plain', 'match') else 'cseq',
                     'rSeq': 'rseqtrs' if translate in ('plain', 'match') else 'rseq',
                     'rcSeq': 'rcseqtrs' if translate in ('plain', 'match') else 'rcseq',
                     'Removed': 'removed',
                     }

    if name in relation_dict:
        act_name = relation_dict[name]
    else:
        raise KeyError(f'Incorrect column name {name}')

    output_string = ''

    if type(act_name) is str:
        if act_name not in ('dseqtrs', 'cseqtrs', 'rseqtrs', 'rcseqtrs'):
            output_string = _readable(value=record[act_name], fp=p) or ''
        else:
            return record[name.lower()] + nl + _trs_frmt(record.trs[act_name], translate=translate, newline=nl, spc=spc)
    elif type(act_name) is list:
        if name == 'CalculatedAmount':
            output_string = f'{_readable(record["molinxg"], fp=p)} / {_readable(record["molesinxg"]*moles_factor, fp=p)} {moles_units}' + \
                            f'({_readable(record["dmolinxg"], fp=p)} / {_readable(record["dmolesinxg"]*moles_factor, fp=p)} {moles_units})'
        elif name =='GC (%)':
            val0, val1, val2, val3 = act_name
            gc = _readable(record[val0][val1], fp=2)
            g = _readable(record[val0][val2], fp=2)
            c = _readable(record[val0][val3], fp=2)
            output_string = f'{gc}{spc}({g}/{c})'
        elif name != 'GC (%)' and len(act_name) == 2:
            val1, val2 = record[act_name[0]], record[act_name[1]]
            output_string = f'{_readable(val1, fp=p)}{spc}({_readable(val2, fp=p)})' if name != 'Tm' \
                else f'{_readable(val1, fp=2)}/{_readable(val2, fp=2)}'        
        else:
            output_sting = ''
    return output_string


def _is_pn(seq: str, strict=False, seqtype: str = None, binary=True):
    """
    check if sequence is polynucleotide of defined type (DNA, RNA (or None - both acceptable))

    :param seq: str  # polynucleotide sequence
    :param strict: bool  # defines the set of allowed letters in the sequence analysed
    :param binary: bool  # defines method of funtion output: True - Yes or No; False - % of ATGCU letters / %
    (if non-strict) of ambiguous letters

    >>> print(_is_pn('ATUGC',strict=True))  # mixed sequence
    False
    >>> print(_is_pn('AUGC',seqtype=DNA))
    False
    >>> print(_is_pn('ATGCNNGGC'))
    True
    >>> print(_is_pn('auuggcc',strict=True,seqtype=RNA))
    True
    >>> print(int(_is_pn('auuggcc',strict=True,seqtype=RNA,binary=False)))
    100

    """
    seq = seq.upper()
    alphabet = 'ATGC' if seqtype == DNA else 'AUGC' if seqtype == RNA else 'ATGCU' if not seqtype else ''
    alphabet = alphabet + ('BDHKMNRSVWY-' if not strict else '')
    cleared_seq = ''.join(letter for letter in seq if letter in alphabet)
    ambiguous_letters = ''.join(letter for letter in seq if letter in 'BDHKMNRSVWY-')

    pn_similarity_percent = len(cleared_seq) / len(seq) * 100
    ambiguous_percent = len(ambiguous_letters) / len(seq) * 100

    if binary:
        return all(letter in alphabet for letter in seq) and not ('T' in seq and 'U' in seq)
    else:
        return pn_similarity_percent if not binary and strict else (pn_similarity_percent, ambiguous_percent)


def _determ_type(seq: str):
    return [st for st in (DNA, RNA) if _is_pn(seq=seq, strict=True, seqtype=st, binary=True)][-1]


def _out_frmt(filename: str):
    """
    determines file-format from file extension
    """
    fext = filename.lower().split('.')[-1]
    return fext[:3] if fext in ('html', 'htm', 'tsv', 'csv') else 'plain'


def _cli_getseq(args_vars: DotDict = None, args_unnamed=()):
    """
    Extract sequence information from command line and returns list
    (like: [DotDict(seqname:, seq:, seqtype:, cseqtype:), ...]) or empty list
    """
    args_vars = DotDict({}) if not args_vars else args_vars

    block_to_parse = args_vars.seq if args_vars.seq else ';'.join([arg for arg in args_unnamed])

    # if "seq" argument not provided - sequences containing strictly ATGCU letters will be found
    strict_alphabet = 'seq' not in args_vars
    return multiseq_parse(block_to_parse, strict=strict_alphabet)


# ============================ user functions ==========================================================================
def MW(seq: str, seqtype=DNA, red=False) -> float:
    """
    Calculates molecular weight for a given polynucleotide molecule
    :param seq: str  # pn sequence
    :param seqtype: str  #(DNA/RNA)
    :return: float
    """
    seqtype = seqtype.upper()
    if seqtype in (DNA, RNA):
        letters_count = {letter: seq.upper().count(letter) for letter in baseMW[seqtype]}
        mw = sum([baseMW[seqtype][letter] * letters_count[letter] for letter in baseMW[
            seqtype]]) + baseMW[seqtype]['synth_corr'] + (baseMW[seqtype]['monophosphate+'] if red else 0)
        return mw
    else:
        raise ValueError(f'Polynucleotide type ({seqtype}) is not supported')


def Tm(seq: str, variant=0, seqtype=DNA, cseqtype=DNA, solution=None, **kwargs):
    """
    Returns Tm calculated for given polynucleotide, such arguments: 
    seq: str -> polynucleotide sequence (should only contain A, T, G, C and U letters)
    variant: 0 or 1 -> older or newer algorithm (0 - older table (SantaLucia J, 1998), 1 - newer table (SantaLucia J,
    Hicks D, 2004)) sequence_type: str -> type of the polynucleotide (DNA / RNA)
    complement_type: str -> type of second strand in the duplex.
    Na, K, Tris, dNTPs, Mg: float -> respective concentrations (mM) in a reaction solution.
    pn_conc: float -> micromolar concentration of polynucleotide (considered selfcomplement)
    
    """

    def sc_corr(seqlen: int, solution: dict):  # Ahsen N et al, 2001. doi: https://doi.org/10.1093/clinchem/47.11.1956
        Na, K, Tris, dNTPs, Mg = DotDict(solution)[('Na', 50), ('K', 0), 
                                                    ('Tris', 0), ('dNTPs', 0.4), ('Mg', 3)]
        if (Na + K + Tris) == 0:
            Na = 50
        freeMg = (Mg - dNTPs) if Mg > dNTPs else 0  # only Mg cations not bind by dNTPs are relevant (molar)
        MC = (Na + K + Tris / 2) # monovalent cations (milimolar)
        MC += 120 * freeMg ** 0.5  # conversion to "monovalent cations"  (Na+ equivalent)
        # if MC > 0:
        MC = MC * 1e-3     
        correction = 0.368 * (seqlen - 1) * math.log(MC)
        return correction, {'Na': Na, 'K': K, 'Tris': Tris, 'dNTPs': dNTPs, 'Mg': Mg, 'pn_conc': pn_conc}
            # return 11.7 * math.log10(MC), {'Na': Na, 'K': K, 'Tris': Tris, 'dNTPs': dNTPs, 'Mg': Mg, 'pn_conc': pn_conc}
        # else:
        #     raise ValueError("The concentration of monovalent ion must be above 0 (Na+ + K+ + Tris)")

    def match_nn(nn: str, table: dict, stype=DNA, cstype=DNA):
        nn = (nn + cs(nn, cstype=cstype)).upper()
        rev_nn = nn[::-1]
        return table[nn] if nn in table else table[rev_nn] if rev_nn in table else (None, None)

    H, S = 0, 0
    if not solution or len(solution) == 0:
        solution = kwargs

    pn_conc = solution.get('pn_conc', 0.025)
    seq = seq.upper()

    seqtype = seqtype.upper()
    if seqtype not in (DNA, RNA):  # sequence type must be DNA or RNA
        raise ValueError('Sequence type (DNA/RNA) must be provided')
    elif not all(letter in "ATGCU" for letter in seq):
        raise ValueError('Non-standard bases found.')
    elif (seqtype == DNA and 'U' in seq) or (seqtype == RNA and 'T' in seq):
        raise ValueError(f'T (U) bases in the RNA (DNA) sequence found')

    # important point! mistakes detected!
    if seqtype == DNA and cseqtype == RNA:
        seq = cs(seq, cstype=RNA)[::-1]
        seqtype, cseqtype = cseqtype, seqtype

    tables = {DNA: {0: nn_dd_classic, 1: nn_dd_2004}, RNA: {RNA: nn_rr, DNA: nn_rd}}
    nn_table = tables[seqtype][variant if seqtype == DNA else cseqtype]

    # for tables including general initiation value 
    H += nn_table.get('initiation', (0, 0))[0]
    S += nn_table.get('initiation', (0, 0))[1]

    # for tables including separated initiation for A or T bases and G or C bases at the ends

    atuinit = nn_table.get('ATinitiation', (0, 0))
    gcinit = nn_table.get('GCinitiation', (0, 0))
    atu_c = mcount(seq[0] + seq[-1], 'ATU', sep='')
    gc_c = mcount(seq[0] + seq[-1], 'GC', sep='')
    H += atuinit[0] *  atu_c + gcinit[0] * gc_c
    S += atuinit[1] *  atu_c + gcinit[1] * gc_c

    # RNA/DNA | DNA/RNA
    # for tables including different initiation values for sequences having only A/T at the ends and for
    # sequences having at least one G/C
    H, S = mwsum((H, S), nn_table.get({False: 'GC-_init', True: 'GC+_init'}[seq[0] in 'GC' or seq[-1] in 'GC'], (0, 0)))

    # main length Tm
    for pos in range(len(seq) - 1):
        # get table values for combination of the next nucleotide pair and complementary pair
        local_seq = seq[pos: pos + 2]
        H, S = mwsum((H, S), match_nn(nn=local_seq, table=nn_table, stype=seqtype, cstype=cseqtype))

    # all sequences are considered selfcomplement
    H, S = mwsum((H, S), nn_table.get('symm_corr', (0, 0)))
    
    Cpn = pn_conc * 1e-6
    correction, actual_solution = sc_corr(len(seq), solution=solution)
    S += correction
    return (1000 * H) / (S +  R * math.log(Cpn)) - 273.15, actual_solution


def fasta_parse(seq_source: str = ''):
    """
    Parses the string containing the sequences read from the fasta file.
    :param seq_source:  str  # string with the fasta content
    :return: list[DotDict]
    """
    seqlist = []
    fastatext = list(filter(bool, re.sub('(>)(.+)\n', r'\1\2:', seq_source).replace('\n', '').split('>')))
    # noinspection PyTypeChecker
    sequences = dict(line.split(':') for line in fastatext)
    for name in sequences:
        if re.search(r'[ .,|;]DNA[ .,|;\s]', name, re.I) and not re.search(r'[ .,|;]RNA[ .,|;\s]', name, re.I):
            seqtype = DNA
        elif re.search(r'[ .,|;]RNA[ .,|;\s]', name, re.I) and not re.search(r'[ .,|;]DNA[ .,|;\s]', name, re.I):
            seqtype = RNA
        else:
            seqtype = None
        seq = strfilter(sequences[name].replace(' ', '').replace('-', '').upper(), filter_symbols='ATGCUBDHKMNRSVWY')
        seqlist.append(DotDict({'seqname': name, 'seq': seq, 'seqtype': seqtype, 'cseqtype': None}))
    return seqlist


def multiseq_parse(seqblock: str, strict=False, namesplit=0):
    
    r"""
    Parses a string containing sequences in the format:
    [sequence_name(':' or ',' or '\t')] sequence [(',' or '\t' )sequence type [(\\\|/)duplex sequence type]]
    where items in square brackets are optional and variants in parentheses are interchangeable.

    :param seqblock: str  # line with sequence-records, separated by ';' or '\n' symbols
    :param strict:  bool  # specifies whether sequences must contain only ATGCU letters or may include ambiguous nt
    :param namesplit:  str | int  #  symbol or position in sequence names to shorten such names by split
    :return:  list  # list of DotDict records: [{'seqname': ..., 'seq': ..., 'seqtype': ..., 'cseqtype': ...}, ...]
    """
    probe = r'^(.+?(?:(:|,)))??([ATGCU' + ('BDHKMNRSVWY' if not strict else '') + \
            r'\- ]+)(?:,[ ,\(\[\{\<]*?([DR]NA) *?(?:[\\\/\|] *?([DR]NA))??)??[ ,\)\]\}\>]*?$'
    
    #print(seqblock)
    # prepare string
    lines = list(filter(bool, conv_resub({'\t': ',', '\n': ';', '\r': ''}, seqblock).strip(';').split(';')))
    # remove redundant symbols
    lines = list(map(lambda s: merge_symbols(s, (':', ';', ' ', '\t', '\n')), lines))
    
    # main action
    out = list(filter(lambda rec: bool(rec.seq),
                      [DotDict(dzip(('seqname', 'seq', 'seqtype', 'cseqtype'),
                                    REGroups(re.search(probe, line, re.IGNORECASE))[1, 3, 4, 5])) for line in lines]))
    #  shorten sequence names if required
    for record in out:  
        record.seq = record.seq.replace('-', '').replace(' ', '')  # remove gaps and spaces
        if record.seqname:
            record.seqname = record.seqname.split(namesplit)[0] if type(namesplit) is str else \
                record.seqname[:namesplit] if type(namesplit) is int and namesplit > 0 else record.seqname
            record.seqname = record.seqname.strip(':, ')
    
    return out


def read_seqfile(filename: str, namesplit: str | int = None) -> list:
    """
    Reads sequences from the specified file

    :param filename: str - name of file to read
    :param namesplit: str|int  # symbol or index of symbol to split long names of sequences
    :return: list  # returns list[DotDict,] with name, seq and seqtype keys
    """
    raw_text = open(filename, 'r').read()
    e = filename.rsplit('.', maxsplit=1)[-1] if '.' in filename else ''  # file extension
    return fasta_parse(seq_source=raw_text) if e in ('fasta', 'fa') else \
        multiseq_parse(seqblock=raw_text, strict=False, namesplit=namesplit)


def pn_prop(record: DotDict | dict, conc: dict, molnum: float | str = 0, 
            mass: float | str = 0, errorstop=True, tm_method=1, red=False):
    """
    Measures several properties of polynucleotides given as sequences

    :param record: DotDict  # a dictionary-like object of the following format: {seqname: '', seq: '', seqtype: '',
        cseqtype: ''}
    :param conc: dict  # concentrations of standard components taken into account when calculating Tm
    :param molnum:  str | float  #  the number of molecules (or moles) of a given polynucleotide to calc. the
        corresponding mass
    :param mass:  str | float  #  the mass of a given polynucleotide to calculate the corresponding number of molecules
    :param errorstop: bool  # determines whether program should throw an exception in case of a mixed sequence (T and U
        nt in one sequence) or records with empty seq field
    :return: DotDict
    """
    # args section
    molecules = _molesconvert(molnum)
    xg = _massconvert(mass)
    if type(record) is dict:
        record = DotDict(record)
    # DotDict method [] for multiple keys with default values
    pnseqname, pnseq, pntype, cpntype = record[('seqname', ''), ('seq', None), ('seqtype', None), ('cseqtype', None)]
    pnseq = pnseq.upper()
    # main properties ==================================================================================================
    raw_seq = pnseq
    filtered_seq = ''.join([letter for letter in pnseq if letter not in "ATGCU"])
    pnseq = ''.join([letter for letter in pnseq if letter in "ATGCU"])  # cleared sequence
    cpnseq = cs(pnseq, cstype=cpntype)  # duplex with cleared sequence
    if pnseq:
        gc = (pnseq.count('G') + pnseq.count('C')) / len(pnseq) * 100
        c = pnseq.count('C') / len(pnseq) * 100
        g = pnseq.count('G') / len(pnseq) * 100
    else:
        gc, c, g = None, None, None
    gc_cont = DotDict({'gc': gc, 'g': g, 'c': c})

    output = DotDict({'seqname': pnseqname or '', 'length': len(pnseq), 'raw_length': len(raw_seq),
                      'seq': pnseq, 'cseq': cpnseq, 'rseq': pnseq[::-1],
                      'rcseq': cpnseq[::-1],  # if empty -> None
                      'seqtype': pntype, 'cseqtype': cpntype, 'mass': mass,
                      'xg': xg, 'removed': ', '.join(set(list(filtered_seq))), 'molnum': molnum, 'molecules': molecules,
                      'sourceseq': raw_seq, 'conc': conc if 'conc' in locals() else dict([('Na', 50), ('K', 0),
                                                                                          ('Tris', 0), ('dNTPs', 0.4),
                                                                                          ('Mg', 3),
                                                                                          ('pn_conc', 0.025)]),
                      'trs':
                          {'dseqtrs': [seqtrans(pnseq[i:]) for i in range(0, 3)],
                           'rseqtrs': [seqtrans(pnseq[::-1][i:]) for i in range(0, 3)],
                           'cseqtrs': [seqtrans(cpnseq[i:]) for i in range(0, 3)],
                           'rcseqtrs': [seqtrans(cpnseq[::-1][i:]) for i in range(0, 3)]}
                      })

    if not pnseq and errorstop:
        raise ValueError('Empty sequence after filtration.')
    elif not pnseq and not errorstop:
        output.seqtype = None
        output.cseqtype = None
    elif all(letter in pnseq for letter in 'TU') and errorstop:
        raise ValueError(f'Mixed T/U nucleotides found in sequence "{pnseqname}": {pnseq}.')
    elif all(letter in pnseq for letter in 'TU') and not errorstop:
        output.seqname = 'mixed_T/U_seq:' + str(pnseqname)
        output.seqtype = None
        output.cseqtype = None
    else:
        if pntype not in (DNA, RNA):
            pntype = _determ_type(pnseq)
            output.seqtype = pntype
        cpntype = pntype if cpntype not in (DNA, RNA) else cpntype
        output.cseqtype = cpntype
        both_dna = pntype == DNA and cpntype == DNA

        # calculations !
        mw = MW(seq=pnseq, seqtype=pntype, red=red)
        dmw = MW(seq=cpnseq, seqtype=cpntype, red=red) + mw
        molw = mw / Avogadro  # weight of one molecule in grammas
        dmolw = dmw / Avogadro  # weight of one molecule of duplex in grammas

        molinxg = xg / molw  # molecules number in x_g
        dmolinxg = xg / dmolw  # duplex molecules number in x_g
        molesinxg = molinxg / Avogadro  # moles number in x_g
        dmolesinxg = dmolinxg / Avogadro # moles number in x_g for duplex
                
        xmolw = float(molw * molecules)  # weight of x molecules
        dxmolw = float(dmolw * molecules)  # weight of x molecules of duplex

        if tm_method in (1, 3):
            tm1, conc = Tm(seq=pnseq, variant=0, seqtype=pntype, cseqtype=cpntype, solution=conc)
            tm1 = int(tm1 * 100) / 100
        else:
            tm1 = None
        if both_dna and tm_method in (2, 3):
            tm2, _ = Tm(seq=pnseq, variant=1, seqtype=pntype, cseqtype=cpntype, solution=conc)
            tm2 = int(tm2 * 100) / 100 if tm2 else tm2 if both_dna else None
        else:  # for duplex with RNA only one NN table used => only one Tm being calculated
            tm2 = None


    # print(pnseq, mw)
    output.update_values(source=dict(locals()), keys=('tm1', 'tm2', 'mw', 'dmw', 'molw', 'dmolw', 'xmolw', 'dxmolw',
                                                      'gc_cont', 'molinxg', 'dmolinxg', 'molesinxg', 'dmolesinxg'))
    return output


def seqtrans(seq: str) -> str:
    """
    :param seq: sequence to translate
    :return: string of aminoacids

    >>> seqtrans('GTCTAGTATGCCCAGTTCGACACCAAACCCGAGAGACACCTACTCTAACA')
    'V*YAQFDTKPERHLL*'
    """
    seq = seq.replace('T', 'U')
    return ''.join((map(lambda x: aa_table[''.join(x)], zip(seq[0::3], seq[1::3], seq[2::3]))))


def cs(seq: str, cstype=None):
    """
    returns complementary sequence
    """

    cstype = DNA if not cstype or cstype not in [DNA, RNA] else cstype
    if type(seq) is str:
        return ''.join(COMPLEMENTS[cstype + '_complement'][letter] for letter in seq)
    else:
        return None


def plain_output(resultlist: DotDict, show_tm=False, translate: str = 'none', hideseq=False):
    """
    Generates human-readable non table output for results, gained by bpna function.

    :param resultlist: DotDict('results':[DotDict(),], 'meta': '', 'header': [], 'conc': DotDict())
    :param show_tm: bool  #  should or should not Tm be reported
    :param translate:  dict  #  mode of translation: plain - not aligned aa sequence, match - aligned to codons,
        any other value (none, off etc.) - no translations
    :param hideseq: bool  # set True to hide sequences in the report
    :return: str
    """

    try:
        term_width = get_terminal_size().columns
    except OSError:
        term_width = 80
    spc = '-' * (term_width - 1) + '\n'

    output_buf = []

    for pnp in resultlist.results:
        if translate in ('match', 'plain'):
            tr_seq, tr_rseq, tr_cseq, tr_rcseq = [_trs_frmt(pnp.trs[direction], translate=translate)
                                                  for direction in ('dseqtrs', 'rseqtrs', 'cseqtrs', 'rcseqtrs')]
        else:
            tr_seq, tr_rseq, tr_cseq, tr_rcseq = ('', '', '', '')

        name = '"' + pnp.seqname + '", ' if pnp.seqname else ''
        filtered_out = f', removed: "{pnp.removed}"' if len(pnp.removed) else ''
        name_str = f'{name}type: {pnp.seqtype} ({pnp.cseqtype}), {pnp.length}nt. ' \
                   f'({pnp.raw_length}nt. initial length{filtered_out})\n'

        mw_str = f'MW: {pnp.mw:.2F} g/mol ({pnp.dmw:.2F} for duplex)' if pnp.mw else 'MW: N/A'
        molw_str = f'1 molecule mass: {pnp.molw:.6E} g ' \
                   f'({pnp.dmolw:.6E} for duplex)' if pnp.molw else f'1 molecule mass: N/A'

        gc, g, c = pnp.gc_cont['gc', 'c', 'g']
        gc_str = f'GC content: {gc:.2F}% (G:{g:.2F}%, C:{c:.2F}%)'
        prop_str = '; '.join((mw_str, molw_str, gc_str, '\n'))

        seq_str = spc + f'{pnp.seq}\n{tr_seq}c:\n{pnp.cseq}\n{tr_cseq}r:\n' \
                        f'{pnp.rseq}\n{tr_rseq}rc:\n{pnp.rcseq}\n{tr_rcseq}' + spc if not hideseq else ''

        tm2 = f'{pnp.tm2:.2F}°C' if pnp.tm2 else "N/A"
        dst, cst = pnp.seqtype, pnp.cseqtype
        tm_str = f'{pnp.tm1:.2F}°C / {tm2}' if pnp.tm1 else 'N/A'
        tm_str = (f'Tm (Tm1 (1998)/Tm2 (2004)) [types: {dst}/{cst}]: ' + tm_str) if show_tm else ''

        numinmass_str = f'Number of molecules in [{pnp.mass}]: {pnp.molinxg:.6E}/{pnp.molesinxg:.6E} mol ({pnp.dmolinxg:.6E}/{pnp.dmolesinxg:.6E} mol for duplex)' \
            if pnp.xg > 0 and pnp.molinxg else f'Number of molecules in [{pnp.mass}]: N/A'

        mol_str = f' molecules' if is_number(pnp.molnum) else f' ({pnp.molecules:.8E} molecules)'

        massofxmolecules_str = f'Mass of [{pnp.molnum}]{mol_str}: {pnp.xmolw:.6E} g ({pnp.dxmolw:.6E} g for duplex)' \
            if pnp.molecules > 0 and pnp.xmolw else f'Mass of [{pnp.molnum}]{mol_str}: N/A'

        additional_str = ';\n'.join((numinmass_str, massofxmolecules_str, tm_str))

        output_buf.append(''.join(['\n' + '=' * (term_width - 1) + '\n', name_str, prop_str, seq_str, additional_str]))

    return ''.join(output_buf)


def make_report(resultlist: DotDict, **kw):
    """
    Generates all types of reports for results, gained by bpna function.

    :param resultlist: DotDict('results':[DotDict(),], 'meta': '', 'header': [], 'conc': DotDict())
    :param kw: # acceptable arguments:
        'translate' - dict  #  mode of translation: plain - not aligned aa sequence, match - aligned to codons,
        any other value (none, off etc.) - no translations; 'namesplit' - str | int - symbol number/symbol to split long
        sequence names;  molnum - float | str - number of molecules (moles) to calc. corresponding mass of a given
        polynucleotide; mass - float | str - mass of polynucleotide to calc. corresponding number of molecules;
        show_tm - bool - set True to include Tm into report; out_format - str - file format to store results
        ('plain' (default), 'htm', 'tsv', 'csv'); hideseq - bool  - set True to hide sequences in the report
    :return: str
    """
    import pandas
    
    [precision, translate, molnum, mass, 
     outformat, show_tm, hideseq, red, moles_units] = DotDict(kw)[('precision', 6), ('translate', 'none'), 
                                                                  ('molnum', 0), ('mass', 0), ('outformat', 'plain'),
                                                                  ('show_tm', False), ('hideseq', False), ('red', False),
                                                                  ('moles_units', 'Mol')
                                                                ]
       
    molnum = _molesconvert(molnum)
    mass = _massconvert(mass)

    header = tuple(filter(bool, ['Name', 'Types', 'Length', 'MW', 'MoleculeMass (g)', 'GC (%)',
                                 'Amount' if molnum else None, 'N_molecules' if molnum else None,
                                 'CalculatedMass (g)' if molnum else None,
                                 'GivenMass' if mass else None, 'CalculatedAmount' if mass else None, 'Tm' if show_tm else None,
                                 'Seq' if not hideseq else None, 'rSeq' if not hideseq else None,
                                 'cSeq' if not hideseq else None, 'rcSeq' if not hideseq else None, 'Removed']))

    if len(resultlist.results) > 0:
        #  prepare all data for presentation: header, metadata, used concentrations, DataFrame with results
        nl, spc, b_in, b_out = ['\n', ' ', '', ''] if outformat != 'htm' else ['<br>', '&nbsp', '<b>', '</b>']
        meta = resultlist.meta.replace('\n', nl).replace('<b>', b_in).replace('</b>', b_out) + nl
        used_conc = f'{b_in}Used concentrations:{b_out}{nl}' \
                    f'Na+:{spc}{resultlist.conc.Na}{spc}mM,{spc}' \
                    f'Mg{spc}2+:{spc}{resultlist.conc.Mg}{spc}mM,{spc}' \
                    f'dNTPs:{spc}{resultlist.conc.dNTPs}{spc}mM,{spc}' \
                    f'polynucleotide:{spc}{resultlist.conc.pn_conc:.2f}{spc}uM,{spc}' \
                    f'Tris:{spc}{resultlist.conc[("Tris", "n/a"),]}{spc}mM,{spc}' \
                    f'K+:{spc}{resultlist.conc[("K", "n/a"),]}{spc}mM{nl}' if show_tm else ''

        # make result "table"
        store_list = [{spc + name + spc: _name_val(name, record=pnp, translate=translate, spc=spc, nl=nl,
                                                   precision=precision, moles_units=moles_units) for name in header
                       } for pnp in resultlist.results if pnp.seq]
        pnp_ds = pandas.DataFrame(store_list)

        if outformat == 'htm':
            ms = pnp_ds.style.set_table_styles([{'selector': 'th', 'props': [('background-color', '#2565AE'),
                                                                             ('color', 'white'),
                                                                             ('font-size', '16'),
                                                                             ('font-weight', 'bold'),
                                                                             ('text-align', 'left'),
                                                                             ('white-space', 'nowrap'),
                                                                             ('border-color', 'silver'),
                                                                             ('border-style', 'solid'),
                                                                             ('border-width', '1px'),
                                                                             ('border-left', 'none'),
                                                                             ('border-right', 'none'),
                                                                             ('border-collapse', 'collapse')]},
                                                {'selector': 'td', 'props': [('text-align', 'left'),
                                                                             ('white-space', 'nowrap'),
                                                                             ('padding-top', '5px'),
                                                                             ('padding-bottom', '5px'),
                                                                             ('padding-left', '10px'),
                                                                             ('padding-right', '10px'),
                                                                             ('font-size', '11pt'),
                                                                             ('font-family', 'monospace'),
                                                                             ('background-color', 'white'),
                                                                             ('border-color', '#7EA3D5'),
                                                                             ('border-style', 'dotted'),
                                                                             ('border-left', 'none'),
                                                                             ('border-right', 'none'),
                                                                             ('border-width', '1px'),
                                                                             ('border-collapse', 'collapse')]},
                                                ])
            # pnp_ds.style.format(precision=6)
            pnp_html = ms.to_html().replace(
                '<style type="text/css">', '<style type="text/css">\ntable {border-collapse: collapse;}')

            selectors = [f"<INPUT type='checkbox' id='{col_id.split(' ')[0]}' checked />"
                         f"<LABEL for='{col_id.split(' ')[0]}'>{col_id.split(' ')[0]}</LABEL>" for col_id in header]
            column_visibility = f"<br><DIV id='colselector' style='background: #7EA3D5; font-family: Courier;" \
                                f"color:white;width: 100%'>&nbsp<b>Column visibility:" \
                                f"</b>&nbsp{'&nbsp&nbsp'.join(selectors)}</DIV>"

            cols_str = '<COL class="_col"/>\n' + '\n'.join([f"<COL class='{cls.split(' ')[0]}'/>" for cls in header])
            pnp_html = pnp_html.replace('<thead>', cols_str + '\n' + '<thead>')
            pnp_html = pnp_html.replace('</style>', f'</style>\n{column_visibility}')

            nb, _, description = meta.partition('<br><br><b>Description:</b>')
            details_tag = "\n<br>\n<DETAILS>\n<SUMMARY style='cursor: pointer;background: #2565AE;list-style:none;" \
                          "box-shadow:1px 1px 2px 2px silver;color: white;width: 400px'>\n" \
                          f"<b>Description:&nbsp;&#8595;</b>\n</SUMMARY>\n{description}\n</DETAILS>" + nl
            meta = nb + nl + details_tag

            col_header_pattern = r'<th.*col\d.+?([rc]?Seq).+?</th>'
            col_names = re.findall(col_header_pattern, pnp_html)
            for col_n in col_names:
                td_loc_pattern = f'class="data row{col_n[3:]} {col_n}'
                td_sub_pattern = f'class="data row{col_n[3:]} {col_n} style="font-family:Courier" id={"th_" + col_n}'
                pnp_html = pnp_html.replace(td_loc_pattern, td_sub_pattern)

            # pnp_html = re.subn(r'(<th.*?col\d{1,2}\") (>&nbsp)([A-z \%\(\)]+?)&nbsp', r'\1 id="th_\3"\2\3&nbsp',
            #                    pnp_html, count=0)[0]

            # javascript functional
            func = "function hideshow()\n" \
                   "    {\n" \
                   "    cb_id = this.id;\n" \
                   "    let class_name = cb_id;\n" \
                   "    let column = document.getElementsByClassName(class_name)[0];\n" \
                   "    if (this.checked) {column.style.visibility='visible'}\n" \
                   "    else {column.style.visibility='collapse'}\n" \
                   "    if ( !document.getElementById('Seq').checked && !document.getElementById('cSeq').checked && " \
                   "!document.getElementById('rSeq').checked && !document.getElementById('rcSeq').checked) " \
                   "{Array.from(document.getElementsByTagName('tbody')[0].children).forEach(tr => " \
                   "tr.style.lineHeight='5px')} else {Array.from(document.getElementsByTagName('tbody')[0].children" \
                   ").forEach(tr => tr.style.lineHeight='normal')} " \
                   "    }"
            script = "document.querySelectorAll('input[type=checkbox]').forEach(function (cb)" \
                     "{cb.addEventListener('click', hideshow)})"
            pnp_html += f'\n<SCRIPT>\n {func}\n{script}\n</SCRIPT>\n'

            pnp_report = '<HTML>\n' + pnp_html.replace('</style>', '</style>' + '\n' + meta + used_conc) + '</HTML>'
            # open('tmp3.html', 'w').write(pnp_report)

        elif outformat in ('tsv', 'csv'):
            dlm = '\t' if outformat == 'tsv' else ','
            pnp_report = meta + used_conc + nl + pnp_ds.to_csv(sep=dlm, line_terminator=nl)
        elif outformat == 'plain':
            pnp_report = plain_output(resultlist=resultlist, show_tm=show_tm, translate=translate, hideseq=hideseq)
        else:
            pnp_report = ''

        return pnp_report
    else:
        return 'Empty sequence list!'


def compose_seqblock(args_vars: DotDict, args_unnamed=()):
    """
    Only for cli runs. Composes block of sequences for downstream analysis

    :param args_vars:  DotDict  # use common_utils.sysargv(...).vars
    :param args_unnamed: list  # use common_utils.sysargv(...).unnamed
    :return:
    """
    filename, namesplit = args_vars[('input', ''), ('namesplit', 0)]
    seqlist = read_seqfile(filename, namesplit=namesplit) if filename else []  # get polynucleotides from file
    seqlist.extend(_cli_getseq(args_vars=args_vars, args_unnamed=args_unnamed))  # get polynucleotide from command line
    return seqlist


# batch polynucleotides analyser
def bpna(seqlist: list, conc: dict, molnum: str | float | int, mass, errorstop=False, red=False):
    """
    Performs analysis of provided block of sequences

    :param seqlist: list  # [DotDict(seqname: '', seq: '', seqtype: '', cseqtype: ''), ]
    :param conc:  dict  " Na, Tris, Mg, dNTPs, pn_conc, K
    :param molnum: float | str  # number of molecules (moles) to calc. corresponding mass of a given
        polynucleotide
    :param mass: float | str  # mass of polynucleotide to calc. corresponding number of molecules
    :param errorstop: bool  # set True to hide sequences in the report
    :return: DotDict
    """
    rl = DotDict({'conc': DotDict({}), 'results': [], 'header': (), 'meta': META})
    rl.results = list(filter(lambda rec: bool(rec.seq), [pn_prop(record=record, molnum=molnum, mass=mass, conc=conc,
                                                                 errorstop=errorstop, tm_method=3, red=red) for record in seqlist]))
    if rl.results:
        rl.conc.update_values(source=rl.results[-1].conc, keys=('Na', 'K', 'Tris', 'Mg', 'dNTPs', 'pn_conc'))
    return rl

