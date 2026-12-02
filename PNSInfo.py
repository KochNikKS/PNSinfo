# import webbrowser
import subprocess
import signal
import os
import platform
import re
from os import path
from common_utils import sysargv, tryfunc, DotDict
from pnsilib import compose_seqblock, make_report, bpna, _out_frmt, multiseq_parse, plain_output
from flask import Flask, request, render_template_string, send_file
from threading import Timer

URL, PORT = '', 0

app = Flask(__name__)

INDEX_HTML = 'request_seq.html'
ARGS = DotDict()
SEQs_ANALISYS_RESULTS = DotDict()
# WEBUI_ARGS = DotDict()

GENERALINFO = """ 
This program calculates some general characteristics of user-provided polynucleotide sequences. 
Sequences (not shorter than 3 nt) may be described in command line, example (elements in brackets are optional): 
"[sequence_name:]ATGCATGC[,DNA or RNA [/DNA or RNA]]" ("DNA or RNA" elements specify types of nucleic acids in 
provided/duplexed sequences).      

(!) This program will not automatically find (in the command line) sequences containing ambiguous nucleotides such 
as N and others. For such sequences "seq" argument should be used: "seq=[name:]sequence[,DNA or RNA[/DNA or RNA]]" or 
"seq=[name1:]SEQUENCE[,sequence_type[/duplex_sequence_type]];[name2:]SEQUENCE[,sequence_type[/duplex_sequence_type]]"
If seq= variable defined, program will not look for sequences throughout other command line arguments. Do not define 
several seq arguments, provide sequences as block with individual sequence records divided by ';' 

Multiple sequences could also be provided using fasta files or text files comprised of lines of the 
following format (elements in the square brackets are optional):
[sequence1_name] TAB SEQUENCE TAB [sequence_type[/duplex_sequence_type]]
or 
[sequence1_name],SEQUENCE,[sequence_type[/duplex_sequence_type]]
or      
[sequence2_name]:SEQUENCE[,sequence_type[/duplex_sequence_type]]
Individual sequence-records may also be separated by ';' instead of line breaks.       

The output may be directed both to the terminal and to files of the following formats: html, csv, tsv and 
terminal output duplication.

Variables (value must be provided, else set to Null):    
seq=                   - unambiguously specifies block of sequence-records, each of which consists of 
                         sequence and, optionally, its name and sequence type

translate=, t=         - describes a method for nucleotide sequences translation presentation: 'none' - no translations
                         will be shown, 'plain' - simple aminoacid sequences, 'match' - aa sequence aligned with 
                         triplets 

in=,  input=           - specified name of the file to read sequences from

out=, output=, store=  - specifies name of the file to write results. File extension will determine file format 
                         used (could be 'csv', 'tsv', 'html'/'htm'; any other extension will determine simple 
                         human-readable format i.e. 'plain'). You can also just specify 'HTML' if there is no need for 
                         a specific html file.  
                         (!) For tsv, csv or html file creation "pandas" module must be installed.

precision=             - the number of the symbols after point for values with scientific notation (1000000 < value 
                         or value < 0.000001); [default: 6]

molnum=                - the number of molecules to calculate weight for (to specify moles one of such units must be 
                         added to the number: mole, moles, kmol, kilomoles, mmol, millimoles, mkmol, umol, 
                         mikromoles, nmol, nanomoles, picomoles, pmol, femtomoles, fmol.

mass=                  - the mass of polynucleotide to calculate corresponding number of molecules. 
                         Units must be provided (acceptable units: 'kg', 'ng', 'mkg', 'ug', 'mg', 'pg', 'fg').
                         Numeric value will be considered as grammas.

namesplit=, ns=        - the symbol or index of a symbol to split long sequence names if required

cliout=                - determines the mode of results output in termianl; could be 'off', 'plain', 'echo'; 
                         [default: 'plain'] 

Na=, K=, Tris=, 
dNTPs=, Mg=, 
pn_conc= 
(polynucleotide uM)    - concentrations for Tm calculation. Could be provided by user, or will be set to standard 
                         Na=50 mM, dNTPs=0.4 mM, MgCl2=3 mM, pn_conc = 0.025 uM

port                   - the port number for webui application

Flags (no need for values):
--help, -h, --info     - show this info without program run

--silent, -s           - prevents opening of the file with the last stored results (for cli runs only)

--hideseq, --hs        - prevents output of sequences and their translations 
--red                  - Restriction Endonucleases Digestion (used only for polynucleotides MW calculations; 
                         otherwise (by default) synthesised polynucleotides' MW will be calculated))
--autorun              - open  web browser automatically (for local cli runs only)

Commands (no need for values):
Tm                     - to run Tm calculation       

webui, ui              - start web application (flask dependent) 

"""


@app.route('/', methods=["GET", "POST"])
def request_sequences():
    global ARGS
    # inf = ARGS.vars[('input', ''), ]
    listcontent = []
    for rec in compose_seqblock(ARGS.vars, ARGS.unnamed):
        seqname = (rec.seqname + ':') if rec.seqname else ''
        seqtype = (',' + rec.seqtype) if rec.seqtype else ''
        cseqtype = ('/' + rec.cseqtype) if rec.cseqtype else ''
        seq = rec.seq
        if seq:
            listcontent.append(seqname+seq+seqtype+cseqtype)
        else:
            continue
    content = ';\n'.join(listcontent)

    with open(path.join('templates', INDEX_HTML), 'r') as rfile:
        context = rfile.read()
    _html_str = context.replace('<DIV id="content"></div>', content)
    return render_template_string(_html_str)


@app.route('/pnsi', methods=['GET', 'POST'])
def pnsi():
    if request.form['form_button'] == "        Feed       ":
        form = request.form
        tm = form.get('tm') == 'checked'
        red = form.get('if_red') == 'checked'
        moles = form.get('moles') == 'checked'

        translate = 'match' if (form.get('trs') == 'on' and form.get('match') == 'on') else \
                    'plain' if (form.get('trs') == 'on' and form.get('match') != 'on') \
                    else 'none'
        namesplit = form['namesplit']
        m_units = form['m_units']  # mass units
        mass = form['mass'] + m_units    
        sa_units = form['sa_units']  # amount of substance units
        molnum = form['molnum'] + (sa_units if sa_units != 'molecules' else '')
        to_units = form['to_units'] # for moles (nMol, pMol etc)
        precision = int(form['precision'])
            
        
        rawseq_block = form['seqbox']
        concentrations = {'Na': tryfunc(float, form['Na']),
                          'K': tryfunc(float, form['K']),
                          'Mg': tryfunc(float, form['Mg']),
                          'Tris': tryfunc(float, form['Tris']),
                          'dNTPs': tryfunc(float, form['dNTPs']),
                          'pn_conc': tryfunc(float, form['pn_conc'])
                          } 
        pnp_report = process_request(seqblock=rawseq_block, namesplit=namesplit, conc=concentrations,
                                     molnum=molnum, mass=mass, moles_units=to_units, tm=tm, translate=translate, red=red, precision=precision)
        ARGS.vars.translate = translate
        ARGS.vars.namesplit = namesplit
        ARGS.vars.conc = concentrations
        ARGS.vars.molnum = molnum
        ARGS.vars.mass = mass
        ARGS.vars.precision = precision

        # ARGS.flags['--red'] = form['if_red']  == 'checked'
        if tm:
            ARGS.commands.append('Tm')

        with open('templates/download_form.html', 'r') as rfile:
            try:
                download_str = rfile.read()
            except:
                download_str = ''

        return render_template_string(download_str + '<br><br>' + pnp_report)
    elif request.form['form_button'] == " Stop service X ":
        stop_service()
    return 'Done'
  

@app.route('/download', methods=['GET', 'POST'])
def download():
    global SEQs_ANALISYS_RESULTS, ARGS
    form = request.form 
    ftype = form['ftypes']
    translate, namesplit, molnum, mass = ARGS.vars['translate', 'namesplit', 'molnum', 'mass']
    tm = 'Tm' in ARGS.commands
    data = make_report(resultlist=SEQs_ANALISYS_RESULTS, translate=ARGS.vars.translate, namesplit=namesplit,
                       molnum=molnum, mass=mass, show_tm=tm, outformat=ftype[:3], hideseq=False, precision=ARGS.vars.precision)
    with open(f'pnsi_results.{ftype}', 'w') as wfile:
        wfile.write(data)
    return send_file(f'pnsi_results.{ftype}', as_attachment=True)


def process_request(seqblock: str, namesplit: str = '0', mass: str = '0', molnum: str = '0', moles_units='Mol', conc=None, tm=False,
                    translate='none', red=False, precision=3):    
    
    seqblock = multiseq_parse(seqblock=seqblock, strict=False, namesplit=namesplit)
   #  print(seqblock)
    pnp_results = bpna(conc=conc, mass=mass, molnum=molnum, seqlist=seqblock, errorstop=False, red=red)
    global SEQs_ANALISYS_RESULTS
    SEQs_ANALISYS_RESULTS = pnp_results
    report = make_report(resultlist=pnp_results, translate=translate, namesplit=namesplit, molnum=molnum, mass=mass, moles_units=moles_units,
                         show_tm=tm, outformat='htm', hideseq=False, precision=precision)
    return report


def stop_service():
    print('Server is shutting down...')
    if platform.system() == 'Windows':
        from win32api import GenerateConsoleCtrlEvent
        GenerateConsoleCtrlEvent(0, 0)
        print('Ctrl-C')
        return "Service stopped."
    elif platform.system() == 'Linux':
        pid = int(re.search(r'\npython *(\d*)', os.popen(f'lsof -i:{PORT}').read()).group(1))
        os.kill(pid, signal.SIGINT)
        return "Service stopped."


def main():
    global URL, PORT, ARGS
    # arguments section ================================================================================================
    default_values = (('molnum', 0), ('mass', 0), ('namesplit', '0'),
                      ('precision', 6), ('input', ''), ('output', ''),
                      ('seq', ''), ('cliout', 'plain'), ('translate', 'none'))
    commands = ('Tm', 'help', 'webui')
    aliases = (('input', 'in'),  ('output', 'out', 'store'),
               ('--noprint', '--np'), ('--help', '-h'), ('--silent', '-s'),
               ('translate', 't'), ('namesplit', 'ns'), ('Tm', 'tm'),
               ('--hideseq', '--hs'), ('webui', 'ui', 'UI', 'Webui', 'WEBUI', 'WebUI'))
    local_args = sysargv(def_vars=default_values, commands=commands, aliases=aliases)
    ARGS = local_args
    in_name, out_name, namesplit, molnum, mass = local_args.vars[('input', ''), ('output', ''), ('namesplit', '0'),
                                                                 ('molnum', 0), ('mass', 0)]
    outfile_format = _out_frmt(out_name)
    trs_seq = local_args.vars.translate
    show_tm = ('Tm' in local_args.commands)
    hideseq = '--hideseq' in local_args.flags
    red = '--red' in local_args.flags

    # ==================================================================================================================
    if 'webui' in local_args.commands or outfile_format == 'htm':
        import webbrowser
    
    if 'webui' in local_args.commands:        
        port = local_args.vars[('port', '5000'), ]
        url = '0.0.0.0'
        # [url, port] = url_port.rsplit(':', maxsplit=1) if ':' in url_port else [url_port, 5000]
        if url and port:            
            URL, PORT = url, int(port)
            ARGS = local_args
            if '--autorun' in local_args.flags:
                Timer(1, lambda: webbrowser.open('http://' + URL+':'+str(PORT))).start()
            app.run(host=url, port=port, debug=True)
        else:
            raise ValueError('Wrong url or port number')

    elif '--help' in local_args.flags:
        print(GENERALINFO) 
    else:
        # preparation ==================================================================================================
        seqblock = compose_seqblock(args_vars=local_args.vars, args_unnamed=local_args.unnamed)
        
        # calculations =================================================================================================
        
        pnpblock = bpna(seqlist=seqblock, molnum=local_args.vars.molnum, mass=local_args.vars.mass, errorstop=True, red=red,
                        conc=local_args.vars.asdict(keys=[('Na', 50), ('K', 0), ('Tris', 0), ('dNTPs', 0.4),
                                                          ('Mg', 3), ('pn_conc', 0.025)], convertor=float)
                        
                        )
        # report =======================================================================================================       
        report = make_report(resultlist=pnpblock, translate=trs_seq, namesplit=namesplit, molnum=molnum, mass=mass,
                             show_tm='Tm' in local_args.commands, outformat=outfile_format, hideseq=hideseq, red=red)
        # console output ===============================================================================================
        if local_args.vars.cliout == 'off':
            cli_output_str = ''
        else:
            cli_output_str = report if (outfile_format == 'plain' or local_args.vars.cliout == 'echo') else \
                plain_output(resultlist=pnpblock, show_tm=show_tm, translate=trs_seq, hideseq=hideseq)
        print(cli_output_str)
        # ==============================================================================================================
        # if out/ouput/store variable defined in cli arguments -> save file
        if out_name:
            fname = out_name if out_name.lower() != 'html' else 'tmpHTML.html'
            open(fname, 'w').write(report)

            # show save file =========================
            if '--silent' not in local_args.flags:
                if outfile_format == 'htm':
                    webbrowser.open(fname)
                else:
                    if platform.system() == 'Darwin':  # macOS
                        subprocess.call(('open', fname))
                    elif platform.system() == 'Windows':  # Windows
                        os.startfile(fname)
                    else:  # linux variants
                        subprocess.call(('xdg-open', fname))
            # =========================================
        # ============================================


if __name__ == "__main__":
    main()

# TODO 'New tab' move up to button "feed"
