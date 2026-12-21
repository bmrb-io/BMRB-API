import os
import re
import subprocess
import tempfile
import zlib
from hashlib import md5
from time import time as unix_time
from typing import List, Dict, Union

import avs_rs
import pynmrstar
import werkzeug.utils
from flask import Blueprint, Response, request, jsonify, send_file, make_response
from pybtex.database import Entry, Person

from bmrbapi.exceptions import ServerException, RequestException
from bmrbapi.utils import querymod
from bmrbapi.utils.configuration import configuration
from bmrbapi.utils.connections import PostgresConnection, RedisConnection
from bmrbapi.utils.querymod import get_valid_entries_from_redis

entry_endpoints = Blueprint('entry', __name__)


# Helper functions defined before the views
def check_valid(entry_id) -> None:
    """ Checks if a given entry ID exists in redis. If not, throws a RequestException."""

    with RedisConnection() as r:
        if not r.exists(querymod.locate_entry(entry_id, r_conn=r)):
            raise RequestException("Entry '%s' does not exist in the public database." % entry_id, status_code=404)


def get_tags(entry_id: str, search_tags: List[str]) -> Dict[str, Dict[str, List[str]]]:
    """ Returns results for the queried tags."""

    # Check the validity of the tags
    for tag in search_tags:
        if "." not in tag:
            raise RequestException("You must provide the tag category to call this method at the entry level. For "
                                   "example, use 'Entry.Title' rather than 'Title'.")

    # Go through the IDs
    entry = next(get_valid_entries_from_redis(entry_id))
    try:
        return {entry[0]: entry[1].get_tags(search_tags)}
    # They requested a tag that doesn't exist
    except ValueError as error:
        raise RequestException(str(error))


def get_loops_by_category(entry_id: str, loop_categories: List[str], format_: str) -> Response:
    """ Returns the matching loops."""

    result = {}

    # Go through the IDs
    for entry in get_valid_entries_from_redis(entry_id):
        result[entry[0]] = {}
        for loop_category in loop_categories:
            matches = entry[1].get_loops_by_category(loop_category)

            if format_ == "rawnmrstar":
                response = make_response("\n".join([str(x) for x in matches]), 200)
                response.mimetype = "text/plain"
                return response
            else:
                matching_loops = [x.get_json(serialize=False) for x in matches]
            result[entry[0]][loop_category] = matching_loops

    return jsonify(result)


def get_saveframes_by_category(entry_id: str, saveframe_categories: List[str], format_: str) -> Response:
    """ Returns the matching saveframes."""

    result = {}

    # Go through the IDs
    entry = next(get_valid_entries_from_redis(entry_id))
    result[entry[0]] = {}
    for saveframe_category in saveframe_categories:
        matches = entry[1].get_saveframes_by_category(saveframe_category)
        if format_ == "rawnmrstar":
            response = make_response("\n".join([str(x) for x in matches]), 200)
            response.mimetype = "text/plain"
            return response
        else:
            matching_frames = [x.get_json(serialize=False) for x in matches]
        result[entry[0]][saveframe_category] = matching_frames
    return jsonify(result)


def get_saveframes_by_name(entry_id: str, saveframe_names: List[str], format_: str) -> Response:
    """ Returns the matching saveframes."""

    result = {}

    # Go through the IDs
    entry = next(get_valid_entries_from_redis(entry_id))
    result[entry[0]] = {}
    for saveframe_name in saveframe_names:
        try:
            sf = entry[1].get_saveframe_by_name(saveframe_name)
            if format_ == "rawnmrstar":
                response = make_response(str(sf), 200)
                response.mimetype = "text/plain"
                return response
            else:
                result[entry[0]][saveframe_name] = sf.get_json(serialize=False)
        except KeyError:
            continue

    return jsonify(result)


def panav_parser(panav_text: bytes) -> dict:
    """ Parses the PANAV data into something jsonify-able."""

    panav_text: str = panav_text.decode()

    lines = panav_text.split("\n")

    # Initialize the result dictionary
    result = {'offsets': {}, 'deviants': [], 'suspicious': [], 'text': panav_text}

    # Variables to keep track of output line numbers
    deviant_line = 5
    suspicious_line = 6

    # There is an error
    if len(lines) < 3:
        raise ServerException("PANAV failed to produce expected output. Output: %s" % panav_text)

    # Check for unusual output
    if "No reference" in lines[0]:
        # Handle the special case when no offsets
        result['offsets'] = {'CO': float(0), 'CA': float(0), 'CB': float(0), 'N': float(0)}
        deviant_line = 1
        suspicious_line = 2
    # Normal output
    else:
        result['offsets']['CO'] = float(lines[1].split(" ")[-1].replace("ppm", ""))
        result['offsets']['CA'] = float(lines[2].split(" ")[-1].replace("ppm", ""))
        result['offsets']['CB'] = float(lines[3].split(" ")[-1].replace("ppm", ""))
        result['offsets']['N'] = float(lines[4].split(" ")[-1].replace("ppm", ""))

    # Figure out how many deviant and suspicious shifts were detected
    num_deviants = int(lines[deviant_line].rstrip().split(" ")[-1])
    num_suspicious = int(lines[suspicious_line + num_deviants].rstrip().split(" ")[-1])
    suspicious_line += num_deviants + 1
    deviant_line += 1

    # Get the deviants
    for deviant in lines[deviant_line:deviant_line + num_deviants]:
        res_num, res, atom, shift = deviant.strip().split(" ")
        result['deviants'].append({"residue_number": res_num, "residue_name": res,
                                   "atom": atom, "chemical_shift_value": shift})

    # Get the suspicious shifts
    for suspicious in lines[suspicious_line:suspicious_line + num_suspicious]:
        res_num, res, atom, shift = suspicious.strip().split(" ")
        result['suspicious'].append({"residue_number": res_num, "residue_name": res,
                                     "atom": atom, "chemical_shift_value": shift})

    # Return the result dictionary
    return result


@entry_endpoints.route('/entry', methods=['POST'])
@entry_endpoints.route('/entry/<entry_id>', methods=['GET'])
def get_entry(entry_id=None):
    """ Returns an entry in the specified format."""

    # Get the format they want the results in
    format_ = request.args.get('format', "json")

    # If they are storing
    if request.method == "POST":
        uploaded_data = request.data

        if not uploaded_data:
            raise RequestException("No data uploaded. Please post the NMR-STAR file as the request body.")

        if request.content_type == "application/json":
            try:
                parsed_star = pynmrstar.Entry.from_json(uploaded_data.decode())
            except (ValueError, TypeError) as e:
                raise RequestException("Invalid uploaded JSON NMR-STAR data. Exception: %s" % e)
        else:
            try:
                parsed_star = pynmrstar.Entry.from_string(uploaded_data.decode())
            except ValueError as e:
                raise RequestException("Invalid uploaded NMR-STAR file. Exception: %s" % e)

        key = md5(uploaded_data).hexdigest()

        with RedisConnection() as r:
            r.setex("uploaded:entry:%s" % key, configuration['redis']['upload_timeout'],
                    zlib.compress(parsed_star.get_json(serialize=True).encode()))

        return jsonify({"entry_id": key, "expiration": unix_time() + configuration['redis']['upload_timeout']})

    # Loading
    else:
        # Make sure it is a valid entry
        check_valid(entry_id)

        # See if they specified more than one of [saveframe, loop, tag]
        args = sum([1 if request.args.get('saveframe_category', None) else 0,
                    1 if request.args.get('saveframe_name', None) else 0,
                    1 if request.args.get('loop', None) else 0,
                    1 if request.args.get('tag', None) else 0])
        if args > 1:
            raise RequestException("Request either loop(s), saveframe(s) by category, saveframe(s) by name, "
                                   "or tag(s) but not more than one simultaneously.")

        # See if they are requesting one or more saveframe
        elif request.args.get('saveframe_category', None):
            return get_saveframes_by_category(entry_id, request.args.getlist('saveframe_category'), format_)

        # See if they are requesting one or more saveframe
        elif request.args.get('saveframe_name', None):
            return get_saveframes_by_name(entry_id, request.args.getlist('saveframe_name'), format_)

        # See if they are requesting one or more loop
        elif request.args.get('loop', None):
            return get_loops_by_category(entry_id, request.args.getlist('loop'), format_)

        # See if they want a tag
        elif request.args.get('tag', None):
            return jsonify(get_tags(entry_id, request.args.getlist('tag')))

        # They want an entry
        else:
            # Get the entry
            entry_id, entry = next(querymod.get_valid_entries_from_redis(entry_id, format_=format_))

            # Bypass JSON encode/decode cycle
            if format_ == "json":
                return Response("""{"%s": %s}""" % (entry_id, entry.decode()), mimetype="application/json")

            # Special case to return raw nmrstar
            elif format_ == "rawnmrstar":
                return Response(entry, mimetype="text/plain")

            # Special case for raw zlib
            elif format_ == "zlib":
                return Response(entry, mimetype="application/zlib")

            # Return the entry in any other format
            return jsonify(entry)


@entry_endpoints.route('/entry/<entry_id>/software')
def get_software_by_entry(entry_id):
    """ Returns the software used on a per-entry basis. """

    if not entry_id:
        raise RequestException("You must specify the entry ID.")

    with PostgresConnection(schema=querymod.get_database_from_entry_id(entry_id)) as cur:
        cur.execute('''
SELECT "Software"."Name", "Software"."Version", task."Task" AS "Task", vendor."Name" AS "Vendor Name"
FROM "Software"
         LEFT JOIN "Vendor" AS vendor
                   ON "Software"."Entry_ID" = vendor."Entry_ID" AND "Software"."ID" = vendor."Software_ID"
         LEFT JOIN "Task" AS task ON "Software"."Entry_ID" = task."Entry_ID" AND "Software"."ID" = task."Software_ID"
WHERE "Software"."Entry_ID" = %s''', [entry_id])

        column_names = [desc[0] for desc in cur.description]
        results = cur.fetchall()

        # If no results, make sure the entry exists
        if len(results) == 0:
            check_valid(entry_id)

        return jsonify({"columns": column_names, "data": results})


@entry_endpoints.route('/entry/<entry_id>/experiments')
def get_experiment_data(entry_id):
    """ Return the experiments available for an entry. """

    # First get the sample components
    with PostgresConnection(schema=querymod.get_database_from_entry_id(entry_id)) as cur:
        sql = '''
SELECT "Mol_common_name", "Isotopic_labeling", "Type", "Concentration_val", "Concentration_val_units", "Sample_ID"
FROM "Sample_component"
WHERE "Entry_ID" = %s'''
        cur.execute(sql, [entry_id])
        stored_results = cur.fetchall()

        # Then get all of the other information
        sql = '''
SELECT me."Entry_ID",
       me."Sample_ID",
       me."ID",
       ns."Manufacturer",
       ns."Model",
       me."Name"                      AS experiment_name,
       ns."Field_strength",
       array_agg(ef."Name")           AS name,
       array_agg(ef."Type")           AS type,
       array_agg(ef."Directory_path") AS directory_path,
       array_agg(ef."Details")        AS details,
       ph."Val"                       AS ph,
       temp."Val"                     AS temp
FROM "Experiment" AS me
         LEFT JOIN "Experiment_file" AS ef
                   ON me."ID" = ef."Experiment_ID" AND me."Entry_ID" = ef."Entry_ID"
         LEFT JOIN "NMR_spectrometer" AS ns
                   ON ns."Entry_ID" = me."Entry_ID" AND ns."ID" = me."NMR_spectrometer_ID"

         LEFT JOIN "Sample_condition_variable" AS ph
                   ON me."Sample_condition_list_ID" = ph."Sample_condition_list_ID" AND
                      ph."Entry_ID" = me."Entry_ID" AND ph."Type" = 'pH'
         LEFT JOIN "Sample_condition_variable" AS temp
                   ON me."Sample_condition_list_ID" = temp."Sample_condition_list_ID" AND
                      temp."Entry_ID" = me."Entry_ID" AND
                      temp."Type" = 'temperature' AND temp."Val_units" = 'K'

WHERE me."Entry_ID" = %s
GROUP BY me."Entry_ID", me."Name", me."ID", ns."Manufacturer", ns."Model", ns."Field_strength", ph."Val",
         temp."Val", me."Sample_ID"
ORDER BY me."Entry_ID", me."ID";'''
        cur.execute(sql, [entry_id])
        all_results = cur.fetchall()

    results = []
    for row in all_results:

        data = []
        if row['name'][0]:
            for x, item in enumerate(row['directory_path']):
                data.append({'type': row['type'][x], 'description': row['details'][x],
                             'url': "https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories/%s/%s/%s" % (
                                 row['Entry_ID'], row['directory_path'][x], row['name'][x])})

        tmp_res = {'Name': row['experiment_name'],
                   'Experiment_ID': row['ID'],
                   'Sample_condition_variable': {'ph': row['ph'],
                                                 'temperature': row['temp']},
                   'NMR_spectrometer': {'Manufacturer': row['Manufacturer'],
                                        'Model': row['Model'],
                                        'Field_strength': row['Field_strength']
                                        },
                   'Experiment_file': data,
                   'Sample_component': []}
        for component in stored_results:
            if component['Sample_ID'] == row['Sample_ID']:
                smp = {'Mol_common_name': component['Mol_common_name'],
                       'Isotopic_labeling': component['Isotopic_labeling'],
                       'Type': component['Type'],
                       'Concentration_val': component['Concentration_val'],
                       'Concentration_val_units': component['Concentration_val_units']}
                tmp_res['Sample_component'].append(smp)

        results.append(tmp_res)
    # If no results, make sure the entry exists
    if len(results) == 0:
        check_valid(entry_id)
    return jsonify(results)

def get_citation_for_entry(entry: pynmrstar.Entry, citation_format: str) -> Union[str, dict]:


    # First lets get all the values we need, later we will format them
    def get_tag(saveframe, tag):
        tag = saveframe.get_tag(tag)
        if not tag:
            return ""
        else:
            return tag[0]

    # Authors and citations
    authors = []
    citations = []
    citation_title, citation_journal, citation_volume_issue, citation_pagination, citation_year = '', '', '', '', ''

    for citation_frame in entry.get_saveframes_by_category("citations"):
        if get_tag(citation_frame, "Class") == "entry citation":
            cl = citation_frame["_Citation_author"]

            # Get the journal information
            citation_journal = get_tag(citation_frame, "Journal_abbrev")
            issue = get_tag(citation_frame, "Journal_issue")
            if issue and issue != ".":
                issue = "(%s)" % issue
            else:
                issue = ""
            volume = get_tag(citation_frame, "Journal_volume")
            if not volume or volume == ".":
                volume = ""
            citation_volume_issue = "%s%s" % (volume, issue)
            citation_year = get_tag(citation_frame, "Year")
            citation_pagination = "%s-%s" % (get_tag(citation_frame, "Page_first"),
                                             get_tag(citation_frame, "Page_last"))
            citation_title = get_tag(citation_frame, "Title").strip()

            # Authors
            for row in cl.get_tag(["Given_name", "Family_name", "Middle_initials"], dict_result=True):
                auth = {"@type": "Person", "givenName": row['Given_name'], "familyName": row['Family_name']}
                if row['Middle_initials'] != ".":
                    auth["additionalName"] = row['Middle_initials']
                authors.append(auth)

            # Citations
            doi = get_tag(citation_frame, "DOI")
            if doi and doi != ".":
                citations.append({"@type": "ScholarlyArticle",
                                  "@id": "https://doi.org/" + doi,
                                  "headline": get_tag(citation_frame, "Title"),
                                  "datePublished": get_tag(citation_frame, "Year")})

    # Figure out last update day, version, and original release
    orig_release, last_update, version = None, None, 1
    for row in entry.get_loops_by_category("Release")[0].get_tag(["Release_number", "Date"], dict_result=True):
        if row['Release_number'] == "1":
            orig_release = row['Date']
        # This triggers when the release number is not set
        try:
            if int(row['Release_number']) >= version:
                last_update = row['Date']
                version = int(row['Release_number'])
        except ValueError:
            pass

    # Title
    title = entry.get_tag("Entry.Title")[0].rstrip()

    # DOI string
    doi = "10.13018/BMR%s" % entry.entry_id
    if entry.entry_id.startswith("bmse") or entry.entry_id.startswith("bmst"):
        doi = "10.13018/%s" % entry.entry_id.upper()

    if citation_format == "json-ld":
        res = {"@context": "http://schema.org",
               "@type": "Dataset",
               "@id": "https://doi.org/10.13018/%s" % doi,
               "publisher": "Biological Magnetic Resonance Bank",
               "datePublished": orig_release,
               "dateModified": last_update,
               "version": "v%s" % version,
               "name": title,
               "author": authors}

        if len(citations) > 0:
            res["citation"] = citations
        return res

    elif citation_format == "bibtex":
        fields = {'publisher': 'Biological Magnetic Resonance Bank',
                  'doi': doi,
                  'url': f'https://doi.org/{doi}',
                  'title': title,
                  'entry_id': entry.entry_id}
        if orig_release:
            fields['year'] = orig_release[0:4]
            fields['month'] = orig_release[5:7]

        bib_authors = []
        for author in authors:
            bib_authors.append(Person(first=author['givenName'], last=author['familyName'],
                                      middle=author.get('additionalName', '')))
        bibtex = Entry('misc', fields=fields, persons={'author': bib_authors})
        bibtex.key = f'bmrb:{entry.entry_id}'

        return bibtex.to_string(bib_format='bibtex')

    elif citation_format == "text":

        names = []
        for x in authors:
            name = x["familyName"] + ", " + x["givenName"][0] + "."
            if "additionalName" in x:
                name += x["additionalName"]
            names.append(name)

        text_dict = {"entry_id": entry.entry_id,
                     "title": title,
                     "citation_title": citation_title,
                     "citation_journal": citation_journal,
                     "citation_volume_issue": citation_volume_issue,
                     "citation_pagination": citation_pagination,
                     "citation_year": citation_year,
                     "author": ", ".join(names),
                     "doi": doi}

        if citation_journal:
            citation = """BMRB ID: %(entry_id)s
%(author)s
%(citation_title)s
%(citation_journal)s %(citation_volume_issue)s pp. %(citation_pagination)s (%(citation_year)s) doi: %(doi)s""" % \
                       text_dict
        else:
            citation = "BMRB ID: %(entry_id)s %(author)s %(title)s doi: %(doi)s" % text_dict
        return citation


@entry_endpoints.route('/entry/<entry_id>/citation')
def get_citation(entry_id):
    """ Return the citation information for an entry in the requested format. """

    format_ = request.args.get('format', "bibtex")
    file_name = request.args.get('file_name', None)

    if not file_name:
        if len(entry_id.split(',')) > 7:
            file_name = 'multiple'
        else:
            file_name = entry_id
    else:
        file_name = 'BMRB-Search-' + werkzeug.utils.secure_filename(file_name)

    entry_data = get_valid_entries_from_redis(entry_id.split(','), max_results=2500)
    citation_data = {_[0]: get_citation_for_entry(_[1], format_) for _ in entry_data}

    if format_ == 'text':
        return Response('\n'.join(citation_data.values()), mimetype="text/plain")
    elif format_ == 'bibtex':
        return Response('\n'.join(citation_data.values()),
                        mimetype="application/x-bibtex",
                        headers={"Content-disposition": "attachment; filename=%s.bib" % file_name})
    elif format_ == 'json-ld':
        return jsonify(citation_data)


@entry_endpoints.route('/entry/<entry_id>/simulate_hsqc')
def simulate_hsqc(entry_id):
    """ Returns the html for a simulated HSQC spectrum. """

    format_ = request.args.get('format', "html")
    filter_ = request.args.get('filter', "all")
    include_sidechain = {"all": True, "backbone": False}[filter_]

    # The PyBMRB exception only fires if the entry ID is valid
    check_valid(entry_id)
    entry_object: pynmrstar.Entry = next(get_valid_entries_from_redis(entry_id))[1]

    from pybmrb import Spectra
    # 18857

    if format_ == 'html':
        with tempfile.NamedTemporaryFile(suffix='.html') as output_file:
            try:
                peak_list = Spectra.n15hsqc(entry_objects=entry_object, legend='residue', show_visualization=False,
                                            output_format='html', output_file=output_file.name)
            except ValueError:
                return 'No amide proton nitrogen chemical shifts found'
            if len(peak_list[0]) == 0:
                return 'No amide proton nitrogen chemical shifts found'
            output_file.seek(0)
            if len(output_file.read()) == 0:
                raise ServerException('PyBMRB failed to generate valid output.')
            return send_file(output_file.name)
    elif format_ in ['csv', 'sparky']:

        with tempfile.NamedTemporaryFile(suffix='.html') as output_file:
            peak_list = Spectra.n15hsqc(entry_objects=entry_object, show_visualization=False)
            Spectra.export_peak_list(peak_list=peak_list, output_format=format_, output_file_name=output_file.name,
                                     include_side_chain=include_sidechain)
            output_file.seek(0)

            if format_ == "sparky":
                response = Response(output_file.read(), mimetype='text/plain')
                response.headers.set("Content-Disposition", 'attachment',
                                     filename=f'{entry_id}_simulated_hsqc_{filter_}.list')
            elif format_ == 'csv':
                response = Response(output_file.read(), mimetype='text/csv')
                response.headers.set("Content-Disposition", 'attachment',
                                     filename=f'{entry_id}_simulated_hsqc_{filter_}.csv')
            return response


AVS_TAGS = ["Assembly_ID", "Entity_assembly_ID", "Entity_ID", "Comp_index_ID", "Comp_ID",
            "Comp_overall_assignment_score", "Comp_typing_score", "Comp_SRO_score",
            "Comp_1H_shifts_analysis_status", "Comp_13C_shifts_analysis_status",
            "Comp_15N_shifts_analysis_status"]


def run_avs(entry_id: str, entry: pynmrstar.Entry, chain_id: str = None) -> dict:
    """ Runs AVS (avs_rs, the Rust port of validate_assignments_31.pl) on an entry, and
    returns the residues it finds anomalous or suspicious as a loop in JSON form, or
    {"error": ...} if it failed. AVS writes 1 as every residue's Entity_assembly_ID; given
    chain_id, for an entry that holds the shifts of that one chain, it is written instead,
    and the residues AVS finds mistyped, which it otherwise leaves out, are returned too. """

    try:
        if chain_id is None:
            star = avs_rs.reports(entry_id, avs_rs.entry_text(entry), ("Anomalous", "Suspicious"))[1]
        else:
            star = avs_rs.entry_reports(entry, ("Mistyped", "Anomalous", "Suspicious")).star
        # The report's three loops all have the category _AVS_analysis, which pynmrstar
        # doesn't allow in one saveframe: the first is the one with a row for each residue.
        # It is left out when there are no such residues.
        residues = re.search(r"^loop_\n.*?^stop_$", star, re.S | re.M)
        if residues:
            loop = pynmrstar.Loop.from_string(residues.group(0)).filter(AVS_TAGS)
        else:
            loop = pynmrstar.Loop.from_scratch("AVS_analysis")
            loop.add_tag(AVS_TAGS)
    except (ValueError, KeyError, IndexError, AttributeError, pynmrstar.exceptions.ParsingError,
            pynmrstar.exceptions.InvalidStateError):
        return {'error': "AVS failed to run on this entry."}
    loop.category = "AVS_analysis"
    if chain_id is not None:
        chain_column = AVS_TAGS.index("Entity_assembly_ID")
        for row in loop.data:
            row[chain_column] = chain_id
    return loop.get_json(serialize=False)


def avs_entry_for(entry: pynmrstar.Entry, saveframe: pynmrstar.Saveframe, cs_loop: pynmrstar.Loop,
                  rows: List[list]) -> pynmrstar.Entry:
    """ An entry for AVS with the given rows of one chemical shift loop as its only
    shifts: the assembly and entity saveframes of the entry, and a copy of the loop's
    saveframe with those rows. """

    reduced = pynmrstar.Entry.from_scratch(entry.entry_id)
    for other in entry:
        if other.category in ("assembly", "entity"):
            reduced.add_saveframe(other)
    shifts = pynmrstar.Saveframe.from_scratch(saveframe.name, saveframe.tag_prefix)
    shifts.add_tags([[tag[0], tag[1]] for tag in saveframe.tags])
    chain_loop = pynmrstar.Loop.from_scratch(cs_loop.category)
    chain_loop.add_tag(cs_loop.get_tag_names())
    chain_loop.data = [list(row) for row in rows]
    shifts.add_loop(chain_loop)
    reduced.add_saveframe(shifts)
    return reduced


def run_panav(cs_loop: pynmrstar.Loop) -> dict:
    """ Runs PANAV on a chemical shift loop, and returns its parsed result, or
    {"error": ...} if it failed. """

    with tempfile.NamedTemporaryFile(dir="/dev/shm") as chem_shifts:
        chem_shifts.write(str(cs_loop).encode())
        chem_shifts.flush()

        panav_location = os.path.join(querymod.SUBMODULE_DIR, "panav/panav.jar")
        try:
            res = subprocess.check_output(["java", "-cp", panav_location, "CLI", "-f", "star", "-i",
                                           chem_shifts.name], stderr=subprocess.STDOUT)
            # There is a -j option that produces a somewhat usable JSON...
            return panav_parser(res)
        except (subprocess.CalledProcessError, ServerException, ValueError, IndexError):
            return {"error": "PANAV failed on this entry."}


def protein_chains(entry: pynmrstar.Entry, cs_loop: pynmrstar.Loop) -> List[tuple]:
    """ The protein chains of a chemical shift loop, for PANAV and AVS, which are only
    for proteins: [(Entity_assembly_ID, the chain's rows)], in the order the loop has
    them. A chain whose entity is known not to be a polypeptide is left out. """

    tags = [tag.lower() for tag in cs_loop.get_tag_names()]

    def column(name):
        name = (cs_loop.category + "." + name).lower()
        return tags.index(name) if name in tags else None

    chain_column, entity_column = column("Entity_assembly_ID"), column("Entity_ID")
    if chain_column is None:
        return [(".", list(cs_loop.data))] if cs_loop.data else []

    polymer_types = {}
    for saveframe in entry.get_saveframes_by_category("entity"):
        entity_id = saveframe.get_tag("ID")
        polymer_type = saveframe.get_tag("Polymer_type")
        entity_type = saveframe.get_tag("Type")
        if entity_id:
            polymer_types[str(entity_id[0])] = (str(entity_type[0]).lower() if entity_type else "",
                                                str(polymer_type[0]).lower() if polymer_type else "")

    def is_protein(entity_id) -> bool:
        entity_type, polymer_type = polymer_types.get(str(entity_id), ("", ""))
        if polymer_type not in ("", ".", "?"):
            return polymer_type.startswith("polypeptide")
        return entity_type in ("", ".", "?", "polymer")

    chains = {}
    for row in cs_loop.data:
        chains.setdefault(str(row[chain_column]), []).append(row)
    return [(chain_id, rows) for chain_id, rows in chains.items()
            if entity_column is None or is_protein(rows[0][entity_column])]


@entry_endpoints.route('/entry/<entry_id>/validate')
def validate_entry(entry_id):
    """ Returns the validation report for the given entry. """

    try:
        entry_id, entry = next(querymod.get_valid_entries_from_redis(entry_id))
    except StopIteration:
        raise RequestException("Entry '%s' does not exist in the public database." % entry_id)

    cs_loops = entry.get_loops_by_category("atom_chem_shift")

    # AVS on the entry as a whole. It files every shift under its entity, residue and atom, so with
    # more than one shift list (or more than one chain of an entity) it checks the first value it
    # was given for each atom: "avs_lists" below has a run for each chain of each list.
    result = {entry_id: {'avs': run_avs(entry_id, entry)}}

    if cs_loops:
        result[entry_id]["avs_lists"] = {}
    position = 0
    for saveframe in entry:
        for cs_loop in saveframe.loops:
            if cs_loop.category.lower() != "_atom_chem_shift":
                continue
            chains = {}
            for chain_id, rows in protein_chains(entry, cs_loop):
                chains[chain_id] = run_avs(entry_id, avs_entry_for(entry, saveframe, cs_loop, rows), chain_id)
            result[entry_id]["avs_lists"][position] = {"chains": chains}
            position += 1

    # PANAV
    if cs_loops:
        # There is at least one chem shift saveframe for this entry. This must be
        # created once, before the loop: creating it per loop kept only the last
        # shift list's result.
        result[entry_id]["panav"] = {}

    # For each chemical shift loop
    for pos, cs_loop in enumerate(cs_loops):
        # The whole list, as always. PANAV reads only the residue numbers, so if the list
        # has more than one chain, this result mixes them: "chains" has one for each.
        whole = run_panav(cs_loop)
        chains = protein_chains(entry, cs_loop)
        if len(chains) == 1 and len(chains[0][1]) == len(cs_loop.data):
            whole["chains"] = {chains[0][0]: {key: value for key, value in whole.items()}}
        else:
            whole["chains"] = {}
            for chain_id, rows in chains:
                chain_loop = pynmrstar.Loop.from_scratch(cs_loop.category)
                chain_loop.add_tag(cs_loop.get_tag_names())
                chain_loop.data = rows
                whole["chains"][chain_id] = run_panav(chain_loop)
        result[entry_id]["panav"][pos] = whole

    return jsonify(result)


@entry_endpoints.route('/list_entries')
def list_entries():
    """ Returns all valid entry IDs by default. If a database is specified than
        only entries from that database are returned. """

    db = querymod.get_db("combined")
    with RedisConnection() as r:
        return jsonify(r.lrange("%s:entry_list" % db, 0, -1))
