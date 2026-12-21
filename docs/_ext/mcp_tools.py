""" Renders the MCP tool reference from mcp/tools.json, a snapshot of the API's GET /tools/ listing
(refresh it with update_mcp_tools.py). Nothing about a tool's arguments is written by hand, so the
reference says exactly what the server's JSON schemas say.

Directives (usable from MyST as ```{mcp-tools}``` and so on):

* ``mcp-tools``: a section per tool (description, how to call it, its arguments, its JSON schema).
  ``:tools:`` names the tools to render, in order, separated by spaces or commas.
* ``mcp-tool-index``: a table of every tool in the snapshot, linking to its section.
* ``mcp-instructions``: the instructions the MCP server gives to clients.
* ``mcp-snapshot``: one line saying where and when the snapshot was taken.

Each tool's section gets the label ``mcp-tool-<name>``, for {ref} links from other pages. A tool in
the snapshot that no ``mcp-tools`` directive renders is a warning, so a refreshed snapshot with a
new tool fails the (warnings as errors) build until the tool is placed on a page.
"""

import json
import os

from docutils import nodes
from docutils.parsers.rst import Directive, directives
from sphinx.util import logging

logger = logging.getLogger(__name__)

SNAPSHOT = os.path.join('mcp', 'tools.json')
BASE_URL = 'https://api.bmrb.io/v2/'

# Schema keywords shown as constraints, and how
CONSTRAINTS = [
    ('minimum', lambda value: 'minimum %s' % value),
    ('maximum', lambda value: 'maximum %s' % value),
    ('exclusiveMinimum', lambda value: 'more than %s' % value),
    ('exclusiveMaximum', lambda value: 'less than %s' % value),
    ('minLength', lambda value: 'at least ' + plural(value, 'character')),
    ('maxLength', lambda value: 'at most ' + plural(value, 'character')),
    ('minItems', lambda value: 'at least ' + plural(value, 'item')),
    ('maxItems', lambda value: 'at most ' + plural(value, 'item')),
]


def load_snapshot(env, note_dependency: bool = True) -> dict:
    """ The snapshot, read afresh each time (it is small), so that pages using it are rebuilt when it
    changes. """

    path = os.path.join(env.srcdir, SNAPSHOT)
    with open(path, encoding='utf-8') as handle:
        snapshot = json.load(handle)
    if note_dependency:
        env.note_dependency(path)
    return snapshot


def label(name: str) -> str:
    return 'mcp-tool-' + name


def type_text(schema: dict) -> str:
    """ A short description of a schema's type, such as "array of string". """

    if 'anyOf' in schema or 'oneOf' in schema:
        return ' or '.join(type_text(option) for option in schema.get('anyOf', schema.get('oneOf')))
    declared = schema.get('type')
    if declared is None:
        return 'any'
    if isinstance(declared, list):
        return ' or '.join(type_text(dict(schema, type=one)) for one in declared)
    if declared == 'array':
        items = schema.get('items')
        return 'array of ' + type_text(items) if items else 'array'
    return declared


def json_text(value) -> str:
    return json.dumps(value, ensure_ascii=False)


def plural(count, word: str) -> str:
    return '%s %s%s' % (count, word, '' if count == 1 else 's')


def constraints(schema: dict, prefix: str = '') -> list:
    """ The schema's constraints, looking into array items too: a list of constraints, each a list of
    nodes. """

    found = []
    if 'enum' in schema:
        values = [nodes.Text(prefix + 'one of ')]
        for position, value in enumerate(schema['enum']):
            if position:
                values.append(nodes.Text(', '))
            values.append(nodes.literal(text=json_text(value)))
        found.append(values)
    for keyword, template in CONSTRAINTS:
        if keyword in schema:
            found.append([nodes.Text(prefix + template(schema[keyword]))])
    if schema.get('uniqueItems'):
        found.append([nodes.Text(prefix + 'no repeated items')])
    if 'pattern' in schema:
        found.append([nodes.Text(prefix + 'matching the regular expression '), nodes.literal(text=schema['pattern'])])
    items = schema.get('items')
    if isinstance(items, dict) and 'properties' not in items:
        found.extend(constraints(items, prefix='each item ' if not prefix else prefix))
    return found


def paragraph(*children) -> nodes.paragraph:
    para = nodes.paragraph()
    for child in children:
        para += nodes.Text(child) if isinstance(child, str) else child
    return para


def describe_property(name: str, schema: dict, required: bool) -> list:
    """ The body of one argument's row: description, default, constraints, and the properties of the
    objects it holds, if any. """

    body = []
    if schema.get('description'):
        body.append(paragraph(schema['description']))
    details = []
    if required:
        details.append(nodes.strong(text='Required.'))
    if 'default' in schema:
        details.extend([nodes.Text(' Default: ' if details else 'Default: '),
                        nodes.literal(text=json_text(schema['default'])), nodes.Text('.')])
    limits = constraints(schema)
    if limits:
        details.append(nodes.Text((' ' if details else '') + 'Allowed: '))
        for position, limit in enumerate(limits):
            if position:
                details.append(nodes.Text('; '))
            details.extend(limit)
        details.append(nodes.Text('.'))
    if details:
        body.append(paragraph(*details))

    objects = schema.get('items') if schema.get('type') == 'array' else schema
    if isinstance(objects, dict) and objects.get('properties'):
        listing = nodes.bullet_list()
        for sub_name, sub_schema in objects['properties'].items():
            item = nodes.list_item()
            sub_required = sub_name in objects.get('required', [])
            item += paragraph(nodes.literal(text=sub_name), ' (' + type_text(sub_schema) + ')')
            item.extend(describe_property(sub_name, sub_schema, sub_required))
            listing += item
        body.append(paragraph('Each item has these properties:' if schema.get('type') == 'array'
                              else 'Properties:'))
        body.append(listing)
    return body


def arguments_table(schema: dict) -> nodes.table:
    table = nodes.table(classes=['mcp-arguments'])
    group = nodes.tgroup(cols=3)
    table += group
    for width in (22, 16, 62):
        group += nodes.colspec(colwidth=width)
    head = nodes.thead()
    row = nodes.row()
    for title in ('Argument', 'Type', 'Description'):
        row += nodes.entry('', paragraph(title))
    head += row
    group += head
    tbody = nodes.tbody()
    required = schema.get('required', [])
    for name, property_schema in schema.get('properties', {}).items():
        row = nodes.row()
        row += nodes.entry('', paragraph(nodes.literal(text=name)))
        row += nodes.entry('', paragraph(type_text(property_schema)))
        row += nodes.entry('', *describe_property(name, property_schema, name in required))
        tbody += row
    group += tbody
    return table


def literal_json(value) -> nodes.literal_block:
    text = json.dumps(value, indent=2, ensure_ascii=False)
    block = nodes.literal_block(text, text)
    block['language'] = 'json'
    return block


class McpToolsDirective(Directive):
    option_spec = {'tools': directives.unchanged_required}

    def run(self):
        env = self.state.document.settings.env
        snapshot = load_snapshot(env)
        tools = {tool['name']: tool for tool in snapshot['tools']}
        wanted = self.options.get('tools', '').replace(',', ' ').split() or list(tools)

        result = []
        for name in wanted:
            if name not in tools:
                logger.warning('mcp-tools: no tool %r in %s', name, SNAPSHOT, location=(env.docname, self.lineno))
                continue
            result.append(self.tool_section(env, tools[name]))
            env.mcp_tools_rendered = getattr(env, 'mcp_tools_rendered', {})
            env.mcp_tools_rendered[name] = env.docname
        return result

    def tool_section(self, env, tool: dict) -> nodes.section:
        name = tool['name']
        section_id = nodes.make_id(label(name))
        section = nodes.section(ids=[section_id], names=[label(name)])
        title = nodes.title()
        title += nodes.literal(text=name)
        section += title
        # Registers the label: the std domain picks up explicit targets on sections
        self.state.document.note_explicit_target(section)

        if tool.get('title'):
            section += paragraph(nodes.emphasis(text=tool['title']))
        for chunk in tool.get('description', '').split('\n\n'):
            section += paragraph(chunk)

        url = BASE_URL + tool.get('path', 'tools/' + name)
        calls = nodes.bullet_list()
        item = nodes.list_item()
        item += paragraph('MCP: call the tool ', nodes.literal(text=name), ' (', nodes.literal(text='tools/call'), ').')
        calls += item
        item = nodes.list_item()
        # Not a link: opened without arguments, most tools answer with an error
        item += paragraph('HTTP: ', nodes.literal(text='POST'), ' or ', nodes.literal(text='GET'), ' ',
                          nodes.literal(text=url), '.')
        calls += item
        section += calls

        schema = tool.get('inputSchema', {})
        properties = schema.get('properties', {})
        rubric = nodes.rubric(text='Arguments')
        section += rubric
        if properties:
            required = schema.get('required', [])
            if not required:
                section += paragraph('All arguments are optional, though most calls need at least one filter.')
            section += arguments_table(schema)
        else:
            section += paragraph('This tool takes no arguments.')

        section += nodes.raw('', '<details class="mcp-schema"><summary>Input schema (JSON)</summary>', format='html')
        section += literal_json(schema)
        section += nodes.raw('', '</details>', format='html')
        if tool.get('outputSchema'):
            section += nodes.raw('', '<details class="mcp-schema"><summary>Output schema (JSON)</summary>',
                                 format='html')
            section += literal_json(tool['outputSchema'])
            section += nodes.raw('', '</details>', format='html')
        return section


class McpToolIndexDirective(Directive):

    def run(self):
        env = self.state.document.settings.env
        snapshot = load_snapshot(env)
        table = nodes.table()
        group = nodes.tgroup(cols=2)
        table += group
        group += nodes.colspec(colwidth=30)
        group += nodes.colspec(colwidth=70)
        head = nodes.thead()
        row = nodes.row()
        row += nodes.entry('', paragraph('Tool'))
        row += nodes.entry('', paragraph('What it does'))
        head += row
        group += head
        body = nodes.tbody()
        for tool in snapshot['tools']:
            row = nodes.row()
            ref = nodes.reference('', '', internal=True, refuri='#', classes=['mcp-tool-ref'])
            ref += nodes.literal(text=tool['name'])
            # Resolved to the tool's section in doctree-resolved, once every page is read
            ref['mcp_tool'] = tool['name']
            row += nodes.entry('', paragraph(ref))
            row += nodes.entry('', paragraph(tool.get('title', '')))
            body += row
        group += body
        return [table]


class McpInstructionsDirective(Directive):

    def run(self):
        snapshot = load_snapshot(self.state.document.settings.env)
        text = snapshot.get('instructions', '').strip()
        block = nodes.literal_block(text, text, classes=['mcp-instructions'])
        block['language'] = 'text'
        return [block]


class McpSnapshotDirective(Directive):

    def run(self):
        snapshot = load_snapshot(self.state.document.settings.env)
        source = snapshot.get('source', BASE_URL + 'tools/')
        return [paragraph('Generated from ', nodes.reference(source, source, refuri=source),
                          ' as it was on ' + snapshot.get('retrieved', 'an unknown date') + '.')]


def resolve_index_links(app, doctree, docname):
    rendered = getattr(app.env, 'mcp_tools_rendered', {})
    for ref in doctree.findall(nodes.reference):
        name = ref.get('mcp_tool')
        if not name:
            continue
        target = rendered.get(name)
        if target is None:
            continue
        uri = app.builder.get_relative_uri(docname, target) if target != docname else ''
        ref['refuri'] = uri + '#' + nodes.make_id(label(name))


def purge(app, env, docname):
    rendered = getattr(env, 'mcp_tools_rendered', {})
    for name in [name for name, doc in rendered.items() if doc == docname]:
        del rendered[name]


def merge(app, env, docnames, other):
    env.mcp_tools_rendered = getattr(env, 'mcp_tools_rendered', {})
    env.mcp_tools_rendered.update(getattr(other, 'mcp_tools_rendered', {}))


def check_all_rendered(app, env):
    rendered = getattr(env, 'mcp_tools_rendered', {})
    for tool in load_snapshot(env, note_dependency=False)['tools']:
        if tool['name'] not in rendered:
            logger.warning('MCP tool %s is in %s but no mcp-tools directive renders it: add it to a page',
                           tool['name'], SNAPSHOT)


def setup(app):
    app.add_directive('mcp-tools', McpToolsDirective)
    app.add_directive('mcp-tool-index', McpToolIndexDirective)
    app.add_directive('mcp-instructions', McpInstructionsDirective)
    app.add_directive('mcp-snapshot', McpSnapshotDirective)
    app.connect('doctree-resolved', resolve_index_links)
    app.connect('env-purge-doc', purge)
    app.connect('env-merge-info', merge)
    app.connect('env-check-consistency', check_all_rendered)
    return {'version': '1.0', 'parallel_read_safe': True, 'parallel_write_safe': True}
