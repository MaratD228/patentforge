"""TF-IDF cosine similarity for document text."""
from collections import Counter
import math
import re
import unicodedata

from docx import Document
from docx.oxml.ns import qn


def docx_text(stream):
    document = Document(stream)
    paragraphs = (
        "".join(node.text or "" for node in paragraph.iter(qn("w:t")))
        for paragraph in document.element.body.iter(qn("w:p"))
    )
    return "\n".join(text for text in paragraphs if text.strip())


def cosine_tfidf(first, second):
    def terms(text):
        return Counter(re.findall(r"[^\W_]+", unicodedata.normalize("NFKC", text).casefold()))

    first_counts, second_counts = terms(first), terms(second)
    if not first_counts or not second_counts:
        raise ValueError("Для сравнения в обоих текстах должны быть слова или числа.")
    common = first_counts.keys() & second_counts.keys()
    shared_weight = (1 + math.log(3 / 3)) ** 2
    individual_weight = (1 + math.log(3 / 2)) ** 2

    def norm_squared(counts):
        return sum(count ** 2 * (shared_weight if token in common else individual_weight)
                   for token, count in counts.items())

    product = sum(first_counts[token] * second_counts[token] * shared_weight for token in common)
    score = product / math.sqrt(norm_squared(first_counts) * norm_squared(second_counts))
    return {"score": min(1.0, score), "shared_terms": len(common),
            "draft_terms": len(first_counts), "reference_terms": len(second_counts)}
